import { readFileSync } from "node:fs";
// GENCODE v43 (hg38) GFF3 over HTTP from data.genomespy.app, tabix-indexed.
import { tableFromIPC } from "@uwdata/flechette";
import init, * as wasm from "../wasm/oxbow_wasm.js";
import { openTabix } from "../src/tabix.js";
import { httpRange, RangeSource } from "../src/ranges.js";
await init({ module_or_path: readFileSync(new URL("../wasm/oxbow_wasm_bg.wasm", import.meta.url)) });
const url = "https://data.genomespy.app/sample-data/gencode.v43.annotation.sorted.gff3.gz";
let requests = 0, bytes = 0;
const counting = (get) => async (s, e, sig) => { const b = await get(s, e, sig); requests++; bytes += b.length; return b; };
let t0 = performance.now();
const gff = await openTabix(wasm, new RangeSource(counting(httpRange(url))), counting(httpRange(url + ".tbi")), { kind: "gff3", keys: ["gene_name", "gene_type", "transcript_id"] });
console.log(`open: ${(performance.now() - t0).toFixed(0)} ms, ${requests} requests, ${(bytes / 1e6).toFixed(2)} MB; contigs=${gff.contigs.length}`);
for (const [chrom, start, end] of [["chr17", 7_660_000, 7_690_000], ["chr17", 7_670_000, 7_700_000], ["chr1", 11_000_000, 13_000_000]]) {
  requests = 0; bytes = 0; t0 = performance.now();
  const rows = tableFromIPC(await gff.query(chrom, start, end)).toArray();
  const types = rows.reduce((m, r) => (m[r.type] = (m[r.type] || 0) + 1, m), {});
  console.log(`${chrom}:${start}-${end}: ${rows.length} features in ${(performance.now() - t0).toFixed(0)} ms, ${requests} requests, ${(bytes / 1e3).toFixed(0)} KB; ${JSON.stringify(types)}`);
  const g = rows.find((r) => r.type === "gene");
  if (g) console.log("   gene:", g.id, g.attributes.gene_name, g.start, g.end, g.strand);
}
