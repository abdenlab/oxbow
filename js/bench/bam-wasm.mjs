// Time a whole-contig BAM read through the wasm build in Node (V8).
//   node bench/bam-wasm.mjs <file.bam> [wasm dir]
// Reports ns/read for one column and for every column.
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { openBam } from "../src/bam.js";

const [file, dir = new URL("../wasm", import.meta.url).pathname] = process.argv.slice(2);
const wasm = await import(pathToFileURL(resolve(dir, "oxbow_wasm.js")).href);
await wasm.default({ module_or_path: readFileSync(resolve(dir, "oxbow_wasm_bg.wasm")) });
const bytes = (b) => async (s, e) => b.subarray(s, Math.min(e, b.length));
const data = readFileSync(file), bai = readFileSync(file + ".bai");
const n = 500_000;
for (const columns of [["flags"], undefined]) {
  const bam = await openBam(wasm, bytes(data), bytes(bai), { columns });
  const [chrom, len] = bam.contigs[0];
  const ts = [];
  for (let i = 0; i < 7; i++) {
    const t = performance.now();
    await bam.query(chrom, 0, Number(len));
    ts.push(performance.now() - t);
  }
  ts.sort((a, b) => a - b);
  console.log(`${columns ? columns.join(",") : "all columns"}: ${((ts[3] * 1e6) / n).toFixed(0)} ns/read`);
}
