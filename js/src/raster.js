import { tableFromArrays, tableToIPC } from "@uwdata/flechette";

/**
 * The raster kernels over Arrow IPC batches.
 *
 * A step is a request object. `aggregates` makes it `rasterize`, `signal`
 * or `statistics` makes it `resample`, and `position` makes it an `events`
 * step that derives members from records. A step's `grid` says where the
 * bins are and how the output is laid out: `{ bin_size: n }`, `{ bins: n }`,
 * `{ edges: column }` or `{ disjoin: true }` (also `"disjoin"`), with
 * optional `zones`, `orient`, `layout` (`"runs"`, the default, or
 * `"zones"`), `coords`, `zone_id` and `bin`. The grid's `zones` may be an
 * array of `[chrom, start, end]` rows or IPC bytes; it is sent to the kernel
 * as a zone table. A step's `contigs` is the input's contig list: a grid
 * without zones is laid on it, and a grid's zones are checked against it.
 */

/** A zone table as IPC bytes, from `[chrom, start, end]` rows. */
export function zonesIPC(rows) {
  const t = tableFromArrays({
    chrom: rows.map((r) => r[0]),
    start: BigInt64Array.from(rows, (r) => BigInt(r[1])),
    end: BigInt64Array.from(rows, (r) => BigInt(r[2])),
  });
  return tableToIPC(t, { format: "stream" });
}

/** Split a step into its grid's zone table (IPC or undefined) and its JSON request. */
function split(request) {
  const grid = request.grid;
  if (grid == null || typeof grid !== "object" || grid.zones == null) return [undefined, request];
  const { zones, ...rest } = grid;
  return [zones instanceof Uint8Array ? zones : zonesIPC(zones), { ...request, grid: rest }];
}

function call(fn, ipc, request) {
  const [zones, rest] = split(request);
  const r = fn(ipc, zones, JSON.stringify(rest));
  return { ipc: r.ipc, report: { unknownContig: r.unknown_contig, clipped: r.clipped, nullLocus: r.null_locus } };
}

/**
 * Member aggregates: `{ contigs?, grid, aggregates }`. `contigs`
 * may be left out when the grid has `zones`; the zones' contigs are then
 * used, of unknown length. With `contigs`, a zone grid takes their lengths,
 * and members are cut to them. A bin outside its contig is an empty bin.
 */
export function rasterize(wasm, ipc, request) {
  return call(wasm.rasterize, ipc, request);
}

/**
 * Statistics of a raster's value columns: `{ contigs, grid, signal,
 * statistics, ... }`. `ipc` is an IPC stream, or a strand dict
 * `{ "+": a, "-": b }` on an oriented grid with zones: `a` is read for the
 * `+` zones and `b` for the `-` zones, and every zone must be on `+` or `-`.
 */
export function resample(wasm, ipc, request) {
  if (isStrandDict(ipc)) {
    const [zones, rest] = split(request);
    if (zones == null) throw new Error("a strand dict needs a grid with zones");
    const r = wasm.resample_strands(ipc["+"], ipc["-"], zones, JSON.stringify(rest));
    return { ipc: r.ipc, report: { unknownContig: r.unknown_contig, clipped: r.clipped, nullLocus: r.null_locus } };
  }
  return call(wasm.resample, ipc, request);
}

/** Whether `x` is a strand dict, `{ "+": a, "-": b }`, rather than IPC bytes. */
function isStrandDict(x) {
  return x != null && !(x instanceof Uint8Array) && typeof x === "object" && "+" in x && "-" in x;
}

/**
 * Rule 8's merge rules over summary records (a zoom level). With `exact`
 * absent or false, a record that crosses a bin edge is weighted by its
 * overlap; with `exact: true`, such a record throws `misaligned: ...`.
 */
export function resampleSummaries(wasm, ipc, request) {
  return call(wasm.resample_summaries, ipc, request);
}

/**
 * Slices at zones: `{ contigs?, zones, signal, orient? }`, a
 * `resample` with `value` over a zone-form grid of 1 bp bins on the zones.
 * Past its contig, a zone's elements are null. The output has `chrom`,
 * `start`, `end`, `reversed` when `orient` is given, and a list column per
 * value column. The grid's constant `bin_size` is dropped, since each list
 * has one element per base.
 * `ipc` may be a strand dict, as for `resample`, when `orient` is given.
 */
export function slice(wasm, ipc, { contigs, zones, signal, orient }) {
  if (zones == null) throw new Error("slice needs zones");
  const grid = { zones, bin_size: 1, layout: "zones" };
  if (orient != null) grid.orient = orient;
  const out = resample(wasm, ipc, { contigs, grid, signal, statistics: ["value"] });
  const names = typeof signal === "string" ? [signal] : [...(signal ?? [])];
  const columns = ["chrom", "start", "end", ...(orient != null ? ["reversed"] : []), ...names];
  return { ...out, ipc: wasm.merge_ipc([out.ipc], [""], columns) };
}

/**
 * The adjacent equal bins of a run-form result merged into runs. Two bins
 * join when they touch, lie on one contig, have the same `zone_id` when the
 * result has one, and have equal statistics (null equals null, NaN equals
 * NaN). With `dropGaps`, the bins whose statistics are all 0 or null are
 * dropped first. `bin` is left out; the result's tag is kept.
 * @param {Uint8Array} ipc a run-form result as an Arrow IPC stream
 * @param {{dropGaps?: boolean}} [opts]
 * @returns {Uint8Array} the runs as an Arrow IPC stream
 */
export function merge(wasm, ipc, { dropGaps = false } = {}) {
  return wasm.merge_runs(ipc, dropGaps);
}

/**
 * Members derived from records, for a `rasterize` step:
 * each record's `position` (`five_prime`, `three_prime`, `midpoint`,
 * `span`) as a row of `chrom, start, end[, strand][, weight]`.
 * `midpoint` needs a `template_length` column, and throws without one.
 * @returns {{ipc: Uint8Array}}
 */
export function events(wasm, ipc, request) {
  const { position, start_shift, end_shift, weight, spliced, stranded } = request;
  return { ipc: wasm.events(ipc, JSON.stringify({ position, start_shift, end_shift, weight, spliced, stranded })) };
}

/**
 * Run one step of either kind; `{ ipc, request, report }`. A step's
 * `filter` (an expression over the input's columns) keeps the rows it is
 * true for before the step runs; it is applied here, not by the kernel.
 */
export function runStep(wasm, ipc, request) {
  if (request.filter) {
    const { filter, ...rest } = request;
    return { ...runStep(wasm, wasm.filter_ipc(ipc, filter), rest), request };
  }
  if (request.position) {
    return { ipc: events(wasm, ipc, request).ipc, request, report: {} };
  }
  const fn = request.aggregates ? rasterize : resample;
  const r = fn(wasm, ipc, request);
  return { ipc: r.ipc, request, report: r.report };
}

/**
 * Add `raster(chrom, start, end, request, opts)` to an opened table: query
 * the region, then run the step. `request.contigs` defaults to the table's.
 */
export function withRaster(wasm, table, contigs) {
  table.raster = async (chrom, start, end, request, opts = {}) => {
    const q = await table.query(chrom, start, end, opts);
    const ipc = q instanceof Uint8Array ? q : q.ipc;
    return runStep(wasm, ipc, { contigs, ...request });
  };
  return table;
}

/**
 * Zone-form bins of `bin` bases over `[start, end)`, one zone per
 * `windowBases`: the `grid` of a step. A bin past
 * the contig's end is an empty bin; clamp `end` to the contig's length
 * for a short last bin instead.
 */
export function denseGrid(chrom, start, end, bin, windowBases = end - start) {
  const zones = [];
  for (let s = start; s < end; s += windowBases) zones.push([chrom, s, Math.min(s + windowBases, end)]);
  return { grid: { zones, bin_size: bin, layout: "zones" } };
}

/**
 * Bins of `bin` bases aligned to multiples of `bin` from the contig's
 * start, covering `[start, end)`: the `grid` of a step. With
 * `contigLength`, the zone ends at the contig's end, so the last bin is
 * short. Without it, a bin past the contig's end is an empty bin, and a
 * bin across it is computed from the bases inside, with `mean0` and
 * `coverage_frac` divided by the full width.
 */
export function alignedBins(chrom, start, end, bin, contigLength) {
  const s = Math.floor(start / bin) * bin;
  let e = Math.ceil(end / bin) * bin;
  if (contigLength != null) e = Math.max(s, Math.min(e, Number(contigLength)));
  return { grid: { zones: [[chrom, s, e]], bin_size: bin } };
}
