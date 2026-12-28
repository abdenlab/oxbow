// Times the kernel calls a browser track makes, on deterministic
// synthetic data the size of a 1 Mb viewport. Runs the current wasm
// (js/wasm) and, when present, a baseline built from another
// commit by scripts/bench-baseline.sh (js/bench/baseline), with
// the same requests. Driven by run.mjs in headless Chromium.
import { tableFromArrays, tableToIPC } from "/node_modules/@uwdata/flechette/dist/flechette.mjs";

async function load(dir) {
  try {
    const m = await import(`${dir}/oxbow_wasm.js`);
    await m.default({ module_or_path: `${dir}/oxbow_wasm_bg.wasm` });
    return m;
  } catch {
    return null;
  }
}
const current = await load("../wasm");
const baseline = await load("./baseline");

let seed = 1;
const rand = () => ((seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648);
const contigs = [["chr1", 248_956_422]];
const W0 = 10_000_000, W1 = 11_000_000;
const ipc = (cols) => tableToIPC(tableFromArrays(cols), { format: "stream" });
const i64 = (a) => BigInt64Array.from(a, (x) => BigInt(x));

// Reads: 100 bp intervals, sorted starts, about 30x over the window.
const nReads = 300_000;
const rs = Array.from({ length: nReads }, () => W0 + Math.floor(rand() * (W1 - W0 - 100))).sort((a, b) => a - b);
const reads = ipc({ chrom: Array(nReads).fill("chr1"), start: i64(rs), end: i64(rs.map((s) => s + 100)) });
// The same reads with one member spanning the whole window first, as a
// long deletion or a spliced read's span would.
const withLong = ipc({ chrom: Array(nReads + 1).fill("chr1"), start: i64([W0, ...rs]), end: i64([W1, ...rs.map((s) => s + 100)]) });
// Runs: disjoint, 1 to 20 bp, with values and small gaps (bigWig base data).
const runS = [], runE = [], runV = [];
for (let p = W0; p < W1; ) {
  const len = 1 + Math.floor(rand() * 20);
  if (rand() > 0.1) { runS.push(p); runE.push(p + len); runV.push(rand() * 10); }
  p += len;
}
const runs = ipc({ chrom: Array(runS.length).fill("chr1"), start: i64(runS), end: i64(runE), value: Float32Array.from(runV) });
// Summaries: 1 kb cells, as a zoom level stores them.
const cs = [];
for (let p = W0; p < W1; p += 1000) cs.push(p);
const summaries = ipc({
  chrom: Array(cs.length).fill("chr1"), start: i64(cs), end: i64(cs.map((s) => s + 1000)), bases_covered: i64(cs.map(() => 900)),
  min: Float32Array.from(cs, () => 0.5), max: Float32Array.from(cs, () => 5), sum: Float64Array.from(cs, () => 2000), sum_squares: Float64Array.from(cs, () => 6000),
});
const window = ipc({ chrom: ["chr1"], start: i64([W0]), end: i64([W1]) });
const zones = ipc({ chrom: Array(1000).fill("chr1"), start: i64(Array.from({ length: 1000 }, (_, i) => W0 + i * 1000)), end: i64(Array.from({ length: 1000 }, (_, i) => W0 + i * 1000 + 1000)) });

const cases = [
  ["depth on the disjoin (300k reads)", (w) => w.rasterize(reads, undefined, JSON.stringify({ contigs, grid: { disjoin: true }, aggregates: ["count"] }))],
  ["read counts per 1 kb bin, one long member (300k reads)", (w) => w.rasterize(withLong, window, JSON.stringify({ contigs, grid: { bin_size: 1000 }, aggregates: ["count"] }))],
  ["read counts per 1 kb bin (300k reads)", (w) => w.rasterize(reads, window, JSON.stringify({ contigs, grid: { bin_size: 1000 }, aggregates: ["count"] }))],
  [`summary and mean per 100 bp (${runS.length} runs)`, (w) => w.resample(runs, window, JSON.stringify({ contigs, grid: { bin_size: 100 }, signal: ["value"], statistics: ["summary", "mean"] }))],
  [`mean0 per 10 bp in zone form (${runS.length} runs)`, (w) => w.resample(runs, window, JSON.stringify({ contigs, grid: { bin_size: 10, layout: "zones" }, signal: ["value"], statistics: ["mean0"] }))],
  [`slices of 1000 zones of 1 kb (${runS.length} runs)`, (w) => w.resample(runs, zones, JSON.stringify({ contigs, grid: { bin_size: 1, layout: "zones" }, signal: ["value"], statistics: ["value"] }))],
  ["zoom resample onto 10 kb bins (1000 cells)", (w) => w.resample_summaries(summaries, window, JSON.stringify({ contigs, grid: { bin_size: 10_000 }, statistics: ["summary"], exact: false }))],
];

const time = (f) => { const t = performance.now(); f(); return performance.now() - t; };
const median = (a) => a.sort((x, y) => x - y)[Math.floor(a.length / 2)];
const measure = (w, f) => {
  if (!w) return null;
  for (let i = 0; i < 2; i++) f(w);
  const ts = [];
  for (let i = 0; i < 9; i++) ts.push(time(() => f(w)));
  return +median(ts).toFixed(1);
};
const rows = [];
for (const [name, f] of cases) {
  let base = null;
  try { base = measure(baseline, f); } catch { base = "n/a"; }
  rows.push({ name, current: measure(current, f), baseline: base });
}
document.getElementById("out").textContent = JSON.stringify(rows);
