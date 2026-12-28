import { RangeSource } from "./ranges.js";
import { openFile } from "./open.js";
import { withRaster, resample, rasterize, runStep, resampleSummaries } from "./raster.js";
import { runScan } from "./scan.js";

/**
 * Open a bigWig or bigBed for region queries.
 * @param {any} wasm the initialized module
 * @param {RangeSource|Function} data a RangeSource or getRange function
 * @param {{schema?: string, coords?: "01"|"11", blockSize?: number}} [opts]
 *   For a bigBed, `schema` declares the base table's columns: `"autosql"`
 *   (the file's own autoSql, the default), `"bedN"`, `"bedN+"`, `"bedN+M"`,
 *   or a named set such as `"narrowPeak"`. A bigWig takes no `schema`.
 *   `coords` is `"01"` (canonical, the default) or `"11"` (1-based output:
 *   starts one greater and labeled `composeq:base = "1"`).
 *   These apply to base data; zoom levels are always canonical and keep
 *   every summary column.
 */
export async function openBbi(wasm, data, { schema, coords = "01", blockSize } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  // The header, and any header structure a writer put past the data
  // (pybigtools writes the chromosome tree there), in two rounds.
  const file = (await openFile(wasm, "bbi", src)).bbi_file();
  // Warm the cache with the base index's header and root node, so a cold
  // query walks the tree with one fewer round trip. Zoom indexes are far
  // apart in the file; warming all of them costs a request each, so they
  // are left to the first query that needs them.
  const roots = file.index_roots();
  void src.fetchRanges([[roots[0], roots[1]]]).catch(() => {});
  const contigs = file.contigs();
  const zoomLevels = file.zoom_levels();
  // The base table and each zoom level's summary table are different tables; made once each.
  const tables = new Map();
  const tableAt = (level) => {
    const k = level == null || level < 0 ? -1 : level;
    if (!tables.has(k)) tables.set(k, k < 0 ? file.table({ schema, coords }) : file.zoom(k, null));
    return tables.get(k);
  };
  /**
   * The zoom level for a resample request, or -1 for base data: the
   * coarsest level whose reduction is at most the narrowest bin width
   * divided by `minRecordsPerBin` (the core's rule, as Python's
   * `level_for`). The narrowest bin width is `grid.bin_size`, or for a
   * `bins` grid the narrowest width of `grid.zones` (the contigs' when the
   * grid has no zones) divided by `grid.bins`, each zone taken as given. A
   * request with no `statistics` or one
   * that summaries cannot give (`value`), a `disjoin` or `edges` grid,
   * and a `bins` grid whose zones are IPC bytes give -1. On a bigBed,
   * whose zoom levels summarize the depth of its features, only a depth
   * request (`statistics` with no `signal`) gets a level; a request that
   * names `signal` resamples feature columns, which zoom levels do not
   * hold, and gives -1. A request with a `filter` or a `position` gives
   * -1 on either kind: zoom records cannot be filtered, and hold no
   * positions.
   * `minRecordsPerBin` (default 2) is a minimum, and nominal: a record can
   * be shorter than its reduction at a gap or a contig's end.
   */
  const levelFor = (request, { minRecordsPerBin = 2 } = {}) => {
    if (typeof minRecordsPerBin !== "number" || !Number.isFinite(minRecordsPerBin) || minRecordsPerBin <= 0) {
      throw new Error(`minRecordsPerBin must be a positive finite number, not ${minRecordsPerBin}`);
    }
    const statistics = request.statistics;
    if (!Array.isArray(statistics) || !wasm.mergeable(statistics)) return -1;
    if (request.filter || request.position) return -1;
    if (file.kind() === "bigbed" && request.signal != null) return -1;
    const width = binWidth(request);
    return width === undefined ? -1 : file.choose_zoom(width, minRecordsPerBin);
  };
  /** The narrowest bin width of a request's grid, or undefined when it cannot be known. */
  const binWidth = (request) => {
    const grid = request.grid;
    if (grid == null || typeof grid !== "object") return undefined;
    if (typeof grid.bin_size === "number") return grid.bin_size;
    if (typeof grid.bins !== "number" || !(grid.bins > 0)) return undefined;
    const zones = grid.zones ?? (request.contigs ?? contigs).map(([name, length]) => [name, 0, length]);
    if (!Array.isArray(zones)) return undefined;
    // Every zone is laid as given, past its contig or not.
    let width = Infinity;
    for (const [, s, e] of zones) width = Math.min(width, Number(e) - Number(s));
    return width === Infinity ? undefined : width / grid.bins;
  };
  const bbi = withRaster(wasm, {
    file,
    table: tableAt(-1),
    kind: file.kind(),
    contigs,
    zoomLevels,
    /**
     * Arrow IPC bytes for the records overlapping `[start, end)`. Pass
     * `level` (zoom index, -1 for base data) or `bpPerPixel` to choose one.
     */
    async query(chrom, start, end, { level, bpPerPixel, pixelsPerRecord = 2, batchSize = 65536, columns, signal } = {}) {
      if (level === undefined) level = bpPerPixel === undefined ? -1 : file.choose_zoom(bpPerPixel, pixelsPerRecord);
      const ipc = await runScan(tableAt(level).scan(chrom, start, end, { batchSize, columns }), src, { signal });
      return { ipc, level };
    },
  }, contigs);
  // A resample request whose bins are wide enough is served from a zoom
  // level by the overlap-weighted merge; otherwise from base data.
  bbi.levelFor = levelFor;
  /**
   * Run a step on a batch read at `level`. On base data the step runs as
   * `runStep` runs it, except that a bigBed depth request (`statistics`
   * with no `signal`) is served as its zoom levels summarize the
   * features: the depth runs (a `disjoin` grid counting the features,
   * runs of count 0 dropped, so a base with no feature is a gap) resampled by
   * their `count`. A `filter` selects the features before the depth is
   * taken, and a `position` request runs as `runStep` runs it. Zoom summaries are merged by the overlap-weighted merge
   * (`exact: false`), which serves any grid. A zoom record that crosses a
   * bin edge is weighted by its overlap, so a bin's `sum`, `mean0` and
   * `coverage_frac` are approximate.
   */
  bbi.rasterBatch = (ipc, request, level) => {
    if (level < 0) {
      const depthStep = request.statistics != null && request.signal == null && request.aggregates == null && !request.position;
      if (file.kind() === "bigbed" && depthStep) {
        const { filter, ...rest } = request;
        const features = filter ? wasm.filter_ipc(ipc, filter) : ipc;
        const depth = rasterize(wasm, features, { contigs, grid: "disjoin", aggregates: ["count"] });
        const full = { contigs, ...rest, signal: ["count"] };
        return { ...resample(wasm, wasm.filter_ipc(depth.ipc, "count > 0"), full), request: filter ? { ...full, filter } : full, level };
      }
      return { ...runStep(wasm, ipc, { contigs, ...request }), level };
    }
    // Summary records carry their state; no value column is involved.
    const { signal: _signal, ...rest } = request;
    const full = { contigs, ...rest, exact: false };
    return { ...resampleSummaries(wasm, ipc, full), request: full, level };
  };
  /**
   * Resample `[start, end)` of `chrom`, from the zoom level `levelFor`
   * picks or from base data. `opts.minRecordsPerBin` goes to `levelFor`;
   * the other options go to `query`.
   */
  bbi.raster = async (chrom, start, end, request, { minRecordsPerBin, ...opts } = {}) => {
    const level = levelFor(request, { minRecordsPerBin });
    const { ipc } = await bbi.query(chrom, start, end, { ...opts, level });
    return bbi.rasterBatch(ipc, request, level);
  };
  return bbi;
}
