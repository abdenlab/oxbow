import { defaultBudget } from "./budget.js";

/**
 * A byte source with a block cache. `getRange(start, end)` fetches
 * `[start, end)` of the file; blocks are cached by index, and evicted by
 * the memory budget the source draws on (`defaultBudget` unless given
 * another). The whole file fetched by `all` (an index) is pinned: it
 * counts toward the budget and is never evicted.
 */
export class RangeSource {
  /**
   * @param {(start: number, end: number, signal?: AbortSignal) => Promise<Uint8Array>} getRange
   * @param {{blockSize?: number, budget?: import("./budget.js").MemoryBudget}} [opts]
   */
  constructor(getRange, { blockSize = 16 * 1024, budget = defaultBudget } = {}) {
    this.getRange = getRange;
    this.blockSize = blockSize;
    this.budget = budget;
    /** @type {Map<number, Uint8Array>} */
    this.cache = new Map();
    /** @type {Map<number, Promise<void>>} blocks being fetched right now */
    this.inflight = new Map();
  }

  /**
   * Fetch the blocks covering `[start, end)`, from cache where possible. A
   * block another caller is already fetching is awaited, not refetched.
   * The blocks returned are the bytes found or fetched by this call, never
   * read back from the cache, so a block evicted meanwhile (by the budget,
   * to make room for a later block of the same request) is still returned.
   */
  async blocks(start, end, signal) {
    const first = Math.floor(start / this.blockSize);
    const last = Math.ceil(end / this.blockSize);
    /** @type {Map<number, Uint8Array>} */
    const got = new Map();
    const missing = [], waits = [];
    for (let b = first; b < last; b++) {
      const cached = this.cache.get(b);
      if (cached) { got.set(b, cached); this.budget.touch(this, b); continue; }
      const pending = this.inflight.get(b);
      if (pending) waits.push(pending); else missing.push(b);
    }
    // One request per run of consecutive missing blocks; each resolves to its blocks.
    const runs = [];
    for (const b of missing) {
      const run = runs[runs.length - 1];
      if (run && run[1] === b) run[1] = b + 1; else runs.push([b, b + 1]);
    }
    for (const [a, z] of runs) {
      const p = this.getRange(a * this.blockSize, z * this.blockSize, signal).then((bytes) => {
        const fetched = new Map();
        for (let b = a; b < z; b++) {
          const off = (b - a) * this.blockSize;
          const block = bytes.subarray(off, Math.min(off + this.blockSize, bytes.length));
          // A block past the end of the file is empty.
          if (block.length) { fetched.set(b, block); this.put(b, block); }
        }
        return fetched;
      }).finally(() => { for (let b = a; b < z; b++) this.inflight.delete(b); });
      for (let b = a; b < z; b++) this.inflight.set(b, p);
      waits.push(p);
    }
    for (const fetched of await Promise.all(waits)) {
      for (const [b, block] of fetched) if (b >= first && b < last) got.set(b, block);
    }
    const out = [];
    for (let b = first; b < last; b++) {
      const block = got.get(b);
      if (block) out.push({ offset: b * this.blockSize, bytes: block });
    }
    return out;
  }

  /**
   * Fetch a list of `[start, end]` ranges concurrently, with ranges closer
   * than `mergeGap` bytes fetched as one request (one larger request beats
   * two round trips). Returns `{offsets, blocks}` for wasm.
   */
  async fetchRanges(ranges, signal, mergeGap = 128 * 1024) {
    const merged = [];
    for (const [s, e] of [...ranges].sort((a, b) => a[0] - b[0])) {
      const last = merged[merged.length - 1];
      if (last && s - last[1] <= mergeGap) last[1] = Math.max(last[1], e);
      else merged.push([s, e]);
    }
    const parts = await Promise.all(merged.map(([s, e]) => this.blocks(s, e, signal)));
    const offsets = [], blocks = [];
    const seen = new Set();
    for (const part of parts) {
      for (const { offset, bytes } of part) {
        if (seen.has(offset)) continue;
        seen.add(offset);
        offsets.push(offset); blocks.push(bytes);
      }
    }
    return { offsets: Float64Array.from(offsets), blocks };
  }

  /** The first `n` bytes, growing by doubling until `enough(bytes)` holds. */
  async head(enough, n = this.blockSize, signal) {
    for (;;) {
      const bytes = concat(await this.blocks(0, n, signal));
      if (enough(bytes) || bytes.length < n) return bytes;
      n *= 2;
    }
  }

  /** The whole file (for an index), fetched once and shared by every caller. */
  all(signal) {
    if (!this.whole) {
      this.whole = this.getRange(0, Infinity, signal).then(
        (bytes) => { this.budget.pin(this, "whole", bytes.length); return bytes; },
        (e) => { this.whole = undefined; throw e; },
      );
    }
    return this.whole;
  }

  put(b, bytes) {
    this.cache.set(b, bytes);
    this.budget.charge(this, b, bytes.length);
  }

  /** Called by the budget to drop a block. */
  evict(b) {
    this.cache.delete(b);
  }
}

function concat(blocks) {
  const out = new Uint8Array(blocks.reduce((n, b) => n + b.bytes.length, 0));
  let i = 0;
  for (const b of blocks) { out.set(b.bytes, i); i += b.bytes.length; }
  return out;
}

/**
 * One RangeSource per URL, so that several tracks on the same file share
 * one block cache and one index.
 */
const sharedSources = new Map();
export function sharedHttpSource(url, opts) {
  let src = sharedSources.get(url);
  if (!src) {
    src = new RangeSource(httpRange(url), opts);
    sharedSources.set(url, src);
  }
  return src;
}

/** HTTP range requests. `end` may be Infinity for "to the end". */
export function httpRange(url, init = {}) {
  return async (start, end, signal) => {
    const headers = { ...(init.headers || {}), Range: `bytes=${start}-${end === Infinity ? "" : end - 1}` };
    const res = await fetch(url, { ...init, headers, signal });
    // A range that starts past the end has no bytes: the caller learns the
    // file's end from an empty answer.
    if (res.status === 416) return new Uint8Array(0);
    if (!(res.status === 206 || (res.status === 200 && start === 0))) {
      throw new Error(`range request failed: ${res.status} ${res.statusText}`);
    }
    return new Uint8Array(await res.arrayBuffer());
  };
}

/** A Blob or File. */
export function blobRange(blob) {
  return async (start, end) => new Uint8Array(await blob.slice(start, end === Infinity ? blob.size : end).arrayBuffer());
}

/** An in-memory file, for tests. */
export function bufferRange(buf) {
  return async (start, end) => buf.subarray(start, end === Infinity ? buf.length : Math.min(end, buf.length));
}
