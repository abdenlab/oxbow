import { readFileSync } from "node:fs";
// ClinVar (hg38) over HTTP from data.genomespy.app, tabix-indexed, sites only.
import { tableFromIPC } from "@uwdata/flechette";
import init, * as wasm from "../wasm/oxbow_wasm.js";
import { openVcf } from "../src/vcf.js";
import { httpRange, RangeSource } from "../src/ranges.js";
await init({ module_or_path: readFileSync(new URL("../wasm/oxbow_wasm_bg.wasm", import.meta.url)) });
const url = "https://data.genomespy.app/sample-data/clinvar_20241215.vcf.gz";
let requests = 0, bytes = 0;
const counting = (get) => async (s, e, sig) => { const b = await get(s, e, sig); requests++; bytes += b.length; return b; };
let t0 = performance.now();
const vcf = await openVcf(wasm, new RangeSource(counting(httpRange(url))), counting(httpRange(url + ".tbi")), { infoFields: ["CLNSIG", "GENEINFO", "CLNVC"] });
console.log(`open: ${(performance.now() - t0).toFixed(0)} ms, ${requests} requests, ${(bytes / 1e6).toFixed(2)} MB; contigs=${vcf.contigs.length}`);
for (const [chrom, start, end] of [["17", 7_660_000, 7_690_000], ["17", 7_670_000, 7_700_000], ["1", 11_000_000, 13_000_000]]) {
  requests = 0; bytes = 0; t0 = performance.now();
  const rows = tableFromIPC(await vcf.query(chrom, start, end)).toArray();
  console.log(`${chrom}:${start}-${end}: ${rows.length} variants in ${(performance.now() - t0).toFixed(0)} ms, ${requests} requests, ${(bytes / 1e3).toFixed(0)} KB`);
  const r = rows[0];
  if (r) console.log("   first:", r.start, r.ref, r.alt, r.info);
}
