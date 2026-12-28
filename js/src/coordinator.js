import { runStep } from "./raster.js";
import { defaultBudget } from "./budget.js";

/**
 * The layer between data sources and tables. A file's records are cached
 * in genome-aligned tiles (`tileBases` bases at base level, scaled by the
 * reduction at a zoom level), so every consumer of a file shares the same
 * decoded batches whatever its own window policy; a query is answered by
 * filtering and concatenating its tiles in wasm. Tables that differ only
 * in their columns share tiles: a tile decoded with more columns serves a
 * request for fewer, projected in the merge, and once two column sets
 * have been asked of the same file, tiles are decoded with their union.
 * Missing tiles that are
 * adjacent are fetched as one scan and split. Raster results are cached
 * per pipeline prefix. Neighboring tiles are prefetched at low priority:
 * only once no foreground fetch is pending. Tiles and raster results are
 * evicted by the memory budget the coordinator draws on (`defaultBudget`
 * unless given another), shared with the range caches below it.
 * Consumers pass an AbortSignal to stop waiting; the underlying work
 * continues and lands in the cache.
 */
/**
 * A string that is the same for equal JSON values: `JSON.stringify` with
 * the keys of every object sorted. Properties whose value is `undefined`
 * are dropped and array order is kept, as in `JSON.stringify`. Two
 * requests that differ only in the order of their properties get the same
 * cache key.
 */
export function canonicalKey(value) {
  return JSON.stringify(value, (_, v) =>
    v && typeof v === "object" && !Array.isArray(v) ? Object.fromEntries(Object.keys(v).sort().map((k) => [k, v[k]])) : v);
}

/** A cache key per table object, for tables opened without one. */
const tableKeys = new WeakMap();
let nextTableKey = 0;
function keyOf(table) {
  if (table.key != null) return table.key;
  let k = tableKeys.get(table);
  if (!k) { k = `table#${++nextTableKey}`; tableKeys.set(table, k); }
  return k;
}

/**
 * What a table's tiles hold. `base` names everything that decides the rows
 * and their values; tables with the same `base` differ at most in
 * `columns`, the columns they decode in their own order (`null` for all of
 * them). A table without `projection` shares tiles with no other table.
 */
function projectionOf(table) {
  return table.projection ?? { base: keyOf(table), columns: null };
}

/** The cache key of a column set: order does not matter. */
const columnsKey = (columns) => (columns ? [...columns].sort().join(",") : "*");

/** Whether a tile decoded with `have` holds every column in `want`. */
const covers = (have, want) => have === null || (want !== null && want.every((c) => have.includes(c)));

/** The number of columns a tile holds; all of them count as the most. */
const width = (entry) => (entry.columns ? entry.columns.length : Infinity);

export class Coordinator {
  constructor(wasm, { budget = defaultBudget, prefetch = 1, tileBases = 16 * 1024 } = {}) {
    this.wasm = wasm;
    this.budget = budget;
    this.prefetchTiles = prefetch;
    this.tileBases = tileBases;
    /** Decoded tiles, keyed by tile and column set. @type {Map<string, {promise: Promise<Uint8Array>, bytes: number, columns: string[] | null}>} */
    this.batches = new Map();
    /** The `batches` keys of each tile, one per column set. @type {Map<string, Set<string>>} */
    this.variants = new Map();
    /** The union of the columns asked of each projection base (`null` for all). @type {Map<string, string[] | null>} */
    this.unions = new Map();
    /** @type {Map<string, {promise: Promise<any>, bytes: number}>} */
    this.results = new Map();
    this.pending = 0;
    /** Prefetch requests, the latest per (table, level). */
    this.queue = new Map();
    this.stats = { queries: 0, fetches: 0, hits: 0, rasters: 0, rasterHits: 0, prefetched: 0 };
  }

  static key(table, chrom, start, end, level) {
    return `${keyOf(table)}|${chrom}|${level}|${start}-${end}`;
  }

  /** Tile width in bases for a table at a level. */
  tileSize(table, level) {
    const r = level >= 0 && table.zoomLevels ? table.zoomLevels[level] : 1;
    return this.tileBases * r;
  }

  /** The tiles `[first, last)` covering `[start, end)`, clipped to the contig. */
  tileRange(table, chrom, start, end, level, contigLength = Infinity) {
    const size = this.tileSize(table, level);
    const { base } = projectionOf(table);
    const tiles = [];
    for (let i = Math.floor(start / size); i < Math.ceil(end / size); i++) {
      const a = i * size, b = Math.min((i + 1) * size, contigLength);
      if (a >= b) break;
      tiles.push({ i, a, b, key: `${base}|${chrom}|${level}|${a}-${b}` });
    }
    return tiles;
  }

  /**
   * The cached or in-flight entry of a tile that holds the columns `want`:
   * of those that do, the one with the fewest columns, so the least is
   * projected away.
   */
  findTile(key, want) {
    let best;
    const set = this.variants.get(key);
    for (const k of set ?? []) {
      const e = this.batches.get(k);
      // An evicted entry leaves its key behind.
      if (!e) { set.delete(k); continue; }
      if (covers(e.columns, want) && (!best || width(e) < width(best))) best = e;
    }
    return best;
  }

  /**
   * The table to decode new tiles with, and the columns it decodes. The
   * columns asked of a projection base accumulate into a union, and new
   * tiles are decoded with the union, so that they serve every consumer of
   * the base: a scan selects its columns (`query(..., {columns})`), so the
   * table itself serves every union. The union only grows, up to all of
   * the file's columns.
   */
  decoder(table) {
    const { base, columns } = projectionOf(table);
    const before = this.unions.has(base) ? this.unions.get(base) : columns;
    const union = before === null || columns === null ? null : [...new Set([...before, ...columns])];
    this.unions.set(base, union);
    return { source: table, decoded: union };
  }

  /**
   * Ensure the tiles are cached or in flight; returns their entries.
   * Adjacent missing tiles are fetched with one scan over their union and
   * split by filtering, unless the table says its rows cannot be split
   * (`coalesce: false`: a slice table, whose one row per query is the
   * tile itself).
   */
  fetchTiles(table, chrom, tiles, level, { background = false } = {}) {
    const { columns } = projectionOf(table);
    const { source, decoded } = this.decoder(table);
    const out = [];
    let run = [];
    const flush = () => {
      if (!run.length) return;
      const a = run[0].a, b = run[run.length - 1].b;
      this.stats.fetches++;
      if (!background) this.pending++;
      const scan = source.query(chrom, a, b, { level, columns: decoded ?? undefined }).then((q) => (q instanceof Uint8Array ? q : q.ipc));
      scan.finally(() => { if (!background) this.pending--; this.drain(); }).catch(() => {});
      for (const t of run) {
        const promise = run.length === 1 ? scan : scan.then((ipc) => this.wasm.filter_ipc(ipc, `end > ${t.a} && start < ${t.b}`));
        const key = `${t.key}#${columnsKey(decoded)}`;
        const entry = this.put(this.batches, key, { key, promise, bytes: 0, columns: decoded });
        if (!this.variants.has(t.key)) this.variants.set(t.key, new Set());
        this.variants.get(t.key).add(key);
        promise.then((ipc) => this.charge(this.batches, key, entry, ipc.length)).catch(() => this.batches.delete(key));
        out.push(entry);
      }
      run = [];
    };
    for (const t of tiles) {
      const entry = this.findTile(t.key, columns);
      if (entry) {
        flush();
        this.stats.hits++;
        this.touch(this.batches, entry.key);
        out.push(entry);
      } else {
        if (run.length && (table.coalesce === false || run[run.length - 1].i + 1 !== t.i)) flush();
        run.push(t);
      }
    }
    flush();
    return out;
  }

  /**
   * The records overlapping `[start, end)`, as IPC bytes: the tiles
   * covering it, concatenated, each keeping the records that start in it
   * (or that overlap the region, for the first tile), so that a record
   * spanning two tiles appears once.
   */
  query(table, chrom, start, end, { level = -1, signal, contigLength } = {}) {
    this.stats.queries++;
    const tiles = this.tileRange(table, chrom, start, end, level, contigLength);
    const entries = this.fetchTiles(table, chrom, tiles, level);
    const exprs = tiles.map((t, j) => (j === 0 ? `end > ${start} && start < ${end}` : `start >= ${t.a} && start < ${end}`));
    const whole = tiles.length === 1 && start <= tiles[0].a && end >= tiles[0].b;
    // A tile decoded with other columns than the table's is projected to them.
    const { columns } = projectionOf(table);
    const project = entries.some((e) => columnsKey(e.columns) !== columnsKey(columns));
    const promise = Promise.all(entries.map((e) => e.promise)).then((ipcs) =>
      whole && !project ? ipcs[0] : this.wasm.merge_ipc(ipcs, exprs, project ? columns : undefined));
    return withSignal(promise, signal);
  }

  /**
   * Run a raster pipeline over a region. Each step's result is cached by
   * the steps so far, so pipelines sharing a prefix share work. For a
   * bigWig or bigBed, `minRecordsPerBin` goes to `table.levelFor`, which
   * picks the zoom level of the first step.
   */
  raster(table, chrom, start, end, steps, contigs, { signal, minRecordsPerBin } = {}) {
    this.stats.rasters++;
    const level = steps.length && table.levelFor ? table.levelFor(steps[0], { minRecordsPerBin }) : -1;
    const base = Coordinator.key(table, chrom, start, end, level);
    let promise = this.query(table, chrom, start, end, { level, contigLength: contigs.find((c) => c[0] === chrom)?.[1] }).then((ipc) => ({ ipc, level }));
    let prefix = base;
    steps.forEach((step, i) => {
      prefix += "|" + canonicalKey(step);
      const key = prefix;
      const cached = this.results.get(key);
      if (cached) {
        this.stats.rasterHits++;
        this.touch(this.results, key);
        promise = cached.promise;
        return;
      }
      const prev = promise;
      const next = prev.then(({ ipc }) => {
        if (i === 0 && table.rasterBatch) return table.rasterBatch(ipc, step, level);
        return { ...runStep(this.wasm, ipc, { contigs, ...step }), level };
      });
      const entry = this.put(this.results, key, { promise: next, bytes: 0 });
      next.then((r) => this.charge(this.results, key, entry, r.ipc.length)).catch(() => this.results.delete(key));
      promise = next;
    });
    return withSignal(promise, signal);
  }

  /**
   * Ask for the tiles on either side of `[start, end)` to be warmed once
   * nothing is pending. A later request for the same table and level
   * replaces an earlier one still queued.
   */
  prefetch(table, chrom, start, end, { level = -1, contigLength = Infinity } = {}) {
    if (!this.prefetchTiles) return;
    const size = this.tileSize(table, level);
    const n = this.prefetchTiles;
    const tiles = [
      ...this.tileRange(table, chrom, Math.max(0, start - n * size), start, level, contigLength),
      ...this.tileRange(table, chrom, end, end + n * size, level, contigLength),
    ].filter((t) => !this.findTile(t.key, projectionOf(table).columns));
    if (!tiles.length) return;
    this.queue.set(`${keyOf(table)}|${level}`, { table, chrom, tiles, level });
    this.drain();
  }

  drain() {
    if (this.pending > 0 || !this.queue.size || this.draining) return;
    this.draining = true;
    const run = () => {
      this.draining = false;
      if (this.pending > 0) return;
      for (const [k, { table, chrom, tiles, level }] of this.queue) {
        this.queue.delete(k);
        const missing = tiles.filter((t) => !this.findTile(t.key, projectionOf(table).columns));
        this.stats.prefetched += missing.length;
        for (const e of this.fetchTiles(table, chrom, missing, level, { background: true })) e.promise.catch(() => {});
      }
    };
    if (typeof requestIdleCallback === "function") requestIdleCallback(run, { timeout: 500 }); else setTimeout(run, 20);
  }

  put(map, key, entry) {
    map.set(key, entry);
    return entry;
  }

  /** The budget's key for an entry of `batches` or `results`. */
  #budgetKey(map, key) {
    return (map === this.batches ? "b:" : "r:") + key;
  }

  touch(map, key) {
    this.budget.touch(this, this.#budgetKey(map, key));
  }

  /**
   * Report an entry's bytes to the budget once its promise resolved. An
   * entry replaced or evicted while in flight is not charged; in-flight
   * entries (no bytes yet) are never evicted.
   */
  charge(map, key, entry, bytes) {
    if (map.get(key) !== entry) return;
    entry.bytes = bytes;
    this.budget.charge(this, this.#budgetKey(map, key), bytes);
  }

  /** Called by the budget to drop an entry. */
  evict(budgetKey) {
    (budgetKey.startsWith("b:") ? this.batches : this.results).delete(budgetKey.slice(2));
  }

  /** The bytes of the settled entries, for inspection. */
  get bytes() {
    let n = 0;
    for (const m of [this.batches, this.results]) for (const e of m.values()) n += e.bytes;
    return n;
  }
}

function withSignal(promise, signal) {
  if (!signal) return promise;
  return new Promise((resolve, reject) => {
    if (signal.aborted) return reject(signal.reason ?? new DOMException("aborted", "AbortError"));
    const onAbort = () => reject(signal.reason ?? new DOMException("aborted", "AbortError"));
    signal.addEventListener("abort", onAbort, { once: true });
    promise.then(resolve, reject).finally(() => signal.removeEventListener("abort", onAbort));
  });
}
