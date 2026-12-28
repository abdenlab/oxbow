/**
 * Drive a wasm `Scan` to completion against a `RangeSource`: ask it what
 * byte ranges it needs, fetch them through the block cache, hand the blocks
 * over, and repeat until it has produced every batch. The same loop serves
 * every format; the scan decides what to ask for (index chunks in groups
 * with early stop, an R-tree walk, one slice).
 *
 * @param {{step: () => Float64Array, add: (offset: number, bytes: Uint8Array) => void, finish: () => Uint8Array, free: () => void}} scan
 * @param {import("./ranges.js").RangeSource} src
 * @param {{signal?: AbortSignal}} [opts]
 * @returns {Promise<Uint8Array>} an Arrow IPC stream of the batches
 */
export async function runScan(scan, src, { signal } = {}) {
  try {
    for (;;) {
      const need = scan.step();
      if (need.length === 0) break;
      const ranges = [];
      for (let i = 0; i < need.length; i += 2) ranges.push([need[i], need[i + 1]]);
      // The scan has already aligned and merged its ranges; fetch them as given.
      const { offsets, blocks } = await src.fetchRanges(ranges, signal, 0);
      signal?.throwIfAborted();
      // Two ranges of one request can share a block; it is added once. A
      // block asked for again in a later step is added again, since the
      // scan may have released it.
      const added = new Set();
      for (let i = 0; i < blocks.length; i++) {
        if (added.has(offsets[i])) continue;
        added.add(offsets[i]);
        scan.add(offsets[i], blocks[i]);
      }
    }
    return scan.finish();
  } finally {
    scan.free();
  }
}
