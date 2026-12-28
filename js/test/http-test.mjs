import { readFileSync } from "node:fs";
// A real-size BAM over HTTP range requests (1000 Genomes, public).
import { tableFromIPC } from "@uwdata/flechette";
import init, * as wasm from "../wasm/oxbow_wasm.js";
import { openBam } from "../src/bam.js";
import { httpRange, RangeSource } from "../src/ranges.js";
await init({ module_or_path: readFileSync(new URL("../wasm/oxbow_wasm_bg.wasm", import.meta.url)) });

const base = "https://s3.amazonaws.com/1000genomes/phase3/data/HG00096/alignment/";
const url = base + "HG00096.mapped.ILLUMINA.bwa.GBR.low_coverage.20120522.bam";

let requests = 0, bytes = 0;
const counting = (get) => async (s, e, sig) => { const b = await get(s, e, sig); requests++; bytes += b.length; return b; };
const data = new RangeSource(counting(httpRange(url)), { blockSize: 64 * 1024 });

let t0 = performance.now();
const t = await openBam(wasm, data, counting(httpRange(url + ".bai")), { tags: [["NM", "i"], ["MD", "Z"]], tagsOther: false });
console.log(`open: ${(performance.now() - t0).toFixed(0)} ms, ${requests} requests, ${(bytes / 1e6).toFixed(1)} MB (header + index); contigs=${t.contigs.length}`);

for (const [chrom, start, end] of [["20", 1_000_000, 1_020_000], ["20", 1_010_000, 1_030_000], ["1", 50_000_000, 50_005_000]]) {
  requests = 0; bytes = 0; t0 = performance.now();
  const plan = t.table.plan(chrom, start, end, data.blockSize);
  const planned = plan.reduce((n, _, i) => i % 2 ? n + plan[i] - plan[i - 1] : n, 0);
  const table = tableFromIPC(await t.query(chrom, start, end));
  console.log(`${chrom}:${start}-${end}: ${table.numRows} reads, ${(performance.now() - t0).toFixed(0)} ms, planned ${(planned / 1e3).toFixed(0)} KB in ${plan.length / 2} ranges, fetched ${requests} requests ${(bytes / 1e3).toFixed(0)} KB`);
  const r = table.toArray()[0];
  if (r) console.log("   first:", r.name, r.chrom, r.start, r.end, r.strand, r.mapping_quality, JSON.stringify(r.cigar), r.tags);
}
