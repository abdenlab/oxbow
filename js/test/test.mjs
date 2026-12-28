// The JS package against the fixtures: each opener's queries, the raster
// pipeline, options and views, and the coordinator's caches.
import { readFileSync } from "node:fs";
import { test } from "node:test";
import assert from "node:assert/strict";
import { tableFromIPC, tableFromArrays, tableToIPC } from "@uwdata/flechette";
import init, * as wasm from "../wasm/oxbow_wasm.js";
import { openBam, openSam } from "../src/bam.js";
import { openBbi } from "../src/bbi.js";
import { openTabix } from "../src/tabix.js";
import { openFasta } from "../src/fasta.js";
import { openVcf, openBcf } from "../src/vcf.js";
import { openCram } from "../src/cram.js";
import { denseGrid, alignedBins, events, slice, merge, zonesIPC, resampleSummaries, rasterize, resample } from "../src/raster.js";
import { Coordinator, canonicalKey } from "../src/coordinator.js";
import { bufferRange, RangeSource } from "../src/ranges.js";
import { runScan } from "../src/scan.js";
import { discover } from "../src/discover.js";

await init({ module_or_path: readFileSync(new URL("../wasm/oxbow_wasm_bg.wasm", import.meta.url)) });

const fixtures = new URL("../../fixtures/", import.meta.url);
const read = (name) => bufferRange(new Uint8Array(readFileSync(new URL(name, fixtures))));
const rows = async (q) => tableFromIPC(q instanceof Uint8Array ? q : q.ipc).toArray();
const numRows = async (q) => tableFromIPC(q instanceof Uint8Array ? q : q.ipc).numRows;

const bam = await openBam(wasm, read("sample.bam"), read("sample.bam.bai"), { tags: [["NM", "i"], ["MD", "Z"]], tagsOther: true });
const bw = await openBbi(wasm, read("sample.bw"));
const gff = await openTabix(wasm, read("sample.sorted.gff.gz"), read("sample.sorted.gff.gz.tbi"), { kind: "gff3", keys: ["gene_name", ["tag", "list"]] });
const bed = await openTabix(wasm, read("sample.bed.gz"), read("sample.bed.gz.tbi"), { kind: "bed", standard: 9 });
const vcf = await openVcf(wasm, read("sample.vcf.gz"), read("sample.vcf.gz.tbi"), { infoFields: ["AC", "AF", "DP"], samples: "*" });

test("bam: a region's reads, with declared and gathered tags", async () => {
  const reads = await rows(await bam.query("chr1", 10_000, 11_000));
  assert.equal(reads.length, 2);
  assert.ok("tags" in reads[0] && "tags_other" in reads[0]);
  assert.equal(await numRows(await bam.query("chr1", 0, 2000)), 0);
});

test("bam: concurrent queries on one table keep their own batches", async () => {
  const counts = await Promise.all([
    bam.query("chr1", 10_000, 11_000, { group: 1 }),
    bam.query("chr1", 946_000, 947_000, { group: 1 }),
    bam.query("chr1", 0, 2000),
  ].map(async (q) => numRows(await q)));
  assert.deepEqual(counts, [2, 1, 0]);
});

test("expressions: a quoted name reads the column, and and follows three-valued logic", async () => {
  const q = await bam.query("chr1", 0, 1_000_000);
  const ipc = q instanceof Uint8Array ? q : q.ipc;
  const flags = (t) => tableFromIPC(t).getChild("flags").toArray();
  const quoted = flags(wasm.filter_ipc(ipc, "`flags` & 4 == 0"));
  assert.ok(quoted.length > 0);
  assert.deepEqual(quoted, flags(wasm.filter_ipc(ipc, "flags & 4 == 0")));
  const v = tableFromIPC(wasm.with_column_ipc(ipc, "v", "null and false")).getChild("v").toArray();
  assert.ok(v.length > 0);
  assert.ok(Array.from(v).every((x) => x === 0));
});

test("with_column_ipc: a name the stream has replaces that column in place", async () => {
  const q = await bam.query("chr1", 0, 1_000_000);
  const ipc = q instanceof Uint8Array ? q : q.ipc;
  const before = tableFromIPC(ipc);
  const after = tableFromIPC(wasm.with_column_ipc(ipc, "mapping_quality", "mapping_quality * 2"));
  const names = (t) => t.schema.fields.map((f) => f.name);
  assert.deepEqual(names(after), names(before));
  const old = Array.from(before.getChild("mapping_quality").toArray());
  assert.deepEqual(Array.from(after.getChild("mapping_quality").toArray()), old.map((x) => (x == null ? null : 2 * x)));
});

test("events: midpoint without a template_length column throws", async () => {
  const q = await bed.query("chr1", 0, 248_956_422);
  const ipc = q instanceof Uint8Array ? q : q.ipc;
  assert.ok(!tableFromIPC(ipc).schema.fields.some((f) => f.name === "template_length"));
  assert.throws(() => events(wasm, ipc, { position: "midpoint" }), /template_length/);
});

test("bigwig: base data, and a zoom level chosen by bpPerPixel", async () => {
  assert.equal(await numRows(await bw.query("chr21", 9_000_000, 11_000_000)), 3);
  const { level } = await bw.query("chr21", 0, 48_129_895, { bpPerPixel: 6_000_000 });
  assert.equal(level, 0);
});

test("bigwig: levelFor is the core rule on the narrowest bin", async () => {
  const [r0, r1, r2] = bw.zoomLevels;
  assert.ok(r1 === 4 * r0 && r2 === 4 * r1, "the fixture's reductions are as the cases assume");
  const mean = (grid, more = {}) => ({ grid, statistics: ["mean"], ...more });
  const cases = [
    // The coarsest level whose reduction is at most the bin over 2, inclusive.
    [mean({ bin_size: 2 * r2 }), 2],
    [mean({ bin_size: 2 * r2 - 1 }), 1],
    [mean({ bin_size: 2 * r1 + 0.5 }), 1],
    [mean({ bin_size: 3 * r1 }), 1],
    [mean({ bin_size: r1 }), 0],
    [mean({ bin_size: 2 * r0 - 1 }), -1],
    [mean({ bin_size: 0 }), -1],
    // Zone starts no longer matter, and zones as IPC bytes are fine with a bin size.
    [mean({ bin_size: 3 * r1, zones: [["chr21", 1, 10 * r1]] }), 1],
    [mean({ bin_size: 3 * r1, zones: zonesIPC([["chr21", 1, 10 * r1]]) }), 1],
    // A `bins` grid: the narrowest zone's width over the bin count.
    [mean({ bins: 2, zones: [["chr21", 0, 10 * r1], ["chr21", r0, r0 + 4 * r1]] }), 1],
    [mean({ bins: 2, zones: [["chr21", 0, 10 * r1], ["chr21", 0, 4 * r1 - 1]] }), 0],
    [mean({ bins: 3 }), bw.file.choose_zoom(48_129_895 / 3, 2)],
    [mean({ bins: 2, zones: zonesIPC([["chr21", 0, 10 * r1]]) }), -1],
    [mean({ bins: 2, zones: [] }), -1],
    // A zone's width is taken as given, past its contig (chr21 is
    // 48,129,895 long) or not.
    [mean({ bins: 1, zones: [["chr21", 48_129_895 - (2 * r1 - 1), 1e10]] }), 2],
    [mean({ bins: 1, zones: [["chr21", 1e9, 1e9 + 2 * r0], ["chr21", 0, 2 * r1]] }), 0],
    [mean({ bins: 1, zones: [["chr21", -r0, 2 * r0], ["chr21", 0, 2 * r1]] }), 0],
    [mean({ bins: 1, zones: [["chr21", 1e9, 1e9 + 2 * r1]] }), 1],
    // What summaries cannot serve.
    [mean({ bin_size: r2 }, { statistics: ["mean", "value"] }), -1],
    [{ grid: { bin_size: r2 } }, -1],
    [{ grid: { bin_size: r2 }, statistics: [] }, 1],
    [mean({ disjoin: true }), -1],
    [mean("disjoin"), -1],
    [mean({ edges: "cuts" }), -1],
  ];
  assert.deepEqual(cases.map(([q]) => bw.levelFor(q)), cases.map(([, l]) => l));
  assert.equal(cases.find(([q]) => q.grid.bins === 3 && !q.grid.zones)[1], 0, "48 Mb over 3 bins reads level 0");
  // `minRecordsPerBin` sets the divisor.
  assert.equal(bw.levelFor(mean({ bin_size: r1 }), { minRecordsPerBin: 1 }), 1);
  assert.equal(bw.levelFor(mean({ bin_size: r2 }), { minRecordsPerBin: 4 }), 1);
  assert.equal(bw.levelFor(mean({ bin_size: r2 }), { minRecordsPerBin: 5 }), 0);
  assert.equal(bw.levelFor(mean({ bin_size: r2 }), { minRecordsPerBin: 0.5 }), 2);
  for (const bad of [0, -1, NaN, Infinity, "2", null]) {
    assert.throws(() => bw.levelFor(mean({ bin_size: r2 }), { minRecordsPerBin: bad }), /minRecordsPerBin must be a positive finite number/);
  }
});

test("bigbed: levelFor answers for a depth request only (ZL CQ5)", async () => {
  const bb = await openBbi(wasm, read("sample.bb"));
  const [r0, r1] = bb.zoomLevels;
  const depth = (grid, more = {}) => ({ grid, statistics: ["mean"], ...more });
  // The same rule as a bigWig's, and as Python's `level_for` on a bigBed.
  assert.equal(bb.levelFor(depth({ bin_size: 2 * r1 })), 1);
  assert.equal(bb.levelFor(depth({ bin_size: 2 * r1 - 1 })), 0);
  assert.equal(bb.levelFor(depth({ bin_size: 2 * r0 - 1 })), -1);
  assert.equal(bb.levelFor(depth({ bin_size: r1 }), { minRecordsPerBin: 1 }), 1);
  assert.equal(bb.levelFor(depth({ bin_size: 100 * bb.zoomLevels.at(-1) })), bb.zoomLevels.length - 1);
  // A request that resamples feature columns, or one with no statistics
  // (a rasterize step), reads base data.
  assert.equal(bb.levelFor(depth({ bin_size: 2 * r1 }, { signal: ["score"] })), -1);
  assert.equal(bb.levelFor({ grid: { bin_size: 2 * r1 }, aggregates: ["count"] }), -1);
  assert.equal(bb.levelFor(depth({ bin_size: 2 * r1 }, { statistics: ["value"] })), -1);
  // Zoom records cannot be filtered and hold no positions.
  assert.equal(bb.levelFor(depth({ bin_size: 2 * r1 }, { filter: "end - start > 300" })), -1);
  assert.equal(bb.levelFor(depth({ bin_size: 2 * r1 }, { position: "start" })), -1);
});

test("bigbed: a filtered depth request reads base data and takes the depth of the kept features", async () => {
  const bb = await openBbi(wasm, read("sample.bb"));
  const len = bb.contigs.find(([c]) => c === "chr21")[1];
  const req = { grid: { bin_size: 6_144_000 }, statistics: ["bases_covered", "sum", "max", "mean"] };
  const filtered = await bb.raster("chr21", 0, len, { ...req, filter: "end - start > 300" });
  assert.equal(filtered.level, -1);
  assert.equal(filtered.request.filter, "end - start > 300");
  const all = await bb.raster("chr21", 0, len, req, { minRecordsPerBin: 1e12 });
  const f = await rows(filtered);
  const a = await rows(all);
  assert.equal(f.length, a.length);
  // The filter keeps fewer features, so the depth is no larger anywhere.
  const sum = (rs) => rs.reduce((x, r) => x + r.sum, 0);
  assert.ok(sum(f) > 0 && sum(f) < sum(a), `${sum(f)} vs ${sum(a)}`);
  for (let i = 0; i < f.length; i++) assert.ok(f[i].bases_covered <= a[i].bases_covered);
  // The same as the depth runs of the filtered features, resampled by hand.
  const { ipc } = await bb.query("chr21", 0, len);
  const runs = rasterize(wasm, wasm.filter_ipc(ipc, "end - start > 300"), { contigs: bb.contigs, grid: "disjoin", aggregates: ["count"] });
  const byHand = await rows(resample(wasm, wasm.filter_ipc(runs.ipc, "count > 0"), { contigs: bb.contigs, ...req, signal: ["count"] }));
  assert.deepEqual(f, byHand);
});

test("bigbed: a depth request gives the same statistics from base data and from a zoom level", async () => {
  const bb = await openBbi(wasm, read("sample.bb"));
  const [, , r2] = bb.zoomLevels;
  const len = bb.contigs.find(([c]) => c === "chr21")[1];
  const statistics = ["bases_covered", "sum", "sum_squares", "min", "max", "mean", "std", "coverage_frac"];
  const drop = (rs) => rs.map(({ nan_count: _k, ...r }) => r);
  // Bins of two level-2 reductions, which read level 2 by default and base
  // data with a large `minRecordsPerBin`. The level's records nest in
  // these bins (the exact merge accepts them), so the merge is exact.
  const req = { grid: { bin_size: 2 * r2 }, statistics };
  const { ipc: level2 } = await bb.query("chr21", 0, len, { level: 2 });
  assert.doesNotThrow(() => resampleSummaries(wasm, level2, { contigs: bb.contigs, ...req, exact: true }));
  const zoom = await bb.raster("chr21", 0, len, req);
  const base = await bb.raster("chr21", 0, len, req, { minRecordsPerBin: 1e9 });
  assert.equal(zoom.level, 2);
  assert.equal(base.level, -1);
  assert.deepEqual(base.request.signal, ["count"]);
  const z = await rows(zoom);
  const b = await rows(base);
  assert.ok(b.some((r) => r.max === 2), "the fixture has overlapping features");
  assert.deepEqual(drop(z), drop(b));
  // A gap is a gap: a bin with no feature has no min, max or mean.
  assert.ok(b.some((r) => r.bases_covered === 0 && r.mean === null));
  // On a grid the records do not nest in, the weighted merge keeps each
  // mean within its bin's min and max (up to rounding), and the total
  // bases_covered is at least the base data's and at most one more per bin.
  const odd = { grid: { bin_size: 3_000_001 }, statistics };
  const zw = await rows(await bb.raster("chr21", 0, len, odd, { minRecordsPerBin: 1 }));
  const bw2 = await rows(await bb.raster("chr21", 0, len, odd, { minRecordsPerBin: 1e9 }));
  assert.equal(zw.length, bw2.length);
  const eps = 1e-9;
  for (const r of zw) if (r.mean !== null) assert.ok(r.min - eps <= r.mean && r.mean <= r.max + eps, JSON.stringify(r));
  const total = (rs) => rs.reduce((a, r) => a + r.bases_covered, 0);
  assert.ok(total(zw) >= total(bw2) && total(zw) <= total(bw2) + zw.length, `${total(zw)} vs ${total(bw2)}`);
  // Through the coordinator, which picks the level from the first step.
  const coord = new Coordinator(wasm);
  const c = await coord.raster(bb, "chr21", 0, len, [req], bb.contigs);
  assert.equal(c.level, 2);
  assert.deepEqual(drop(await rows(c)), drop(z));
});

test("bigbed: a rasterize step on base data", async () => {
  const bb = await openBbi(wasm, read("sample.bb"));
  const len = bb.contigs.find(([c]) => c === "chr21")[1];
  const r = await bb.raster("chr21", 0, len, { grid: { bin_size: 1_000_000 }, aggregates: ["count"] });
  assert.equal(r.level, -1);
  const counts = (await rows(r)).map((x) => x.count);
  assert.ok(counts.reduce((a, b) => a + b, 0) >= 100, "each feature counts at least once");
});

test("bigbed: every record of a contig", async () => {
  const bb = await openBbi(wasm, read("sample.bb"));
  assert.equal(await numRows(await bb.query("chr21", 0, 48_129_895)), 100);
});

test("gff3: a declared string key gives a string", async () => {
  const feats = await rows(await gff.query("chr1", 497_000, 498_000));
  assert.equal(feats.length, 1);
  assert.equal(typeof feats[0].attributes.gene_name, "string");
});

test("bed9: typed standard columns", async () => {
  assert.equal(await numRows(await bed.query("chr1", 1_000_000, 2_000_000)), 3);
});

test("fasta: a slice past the contig end is padded with N, and reverse-complemented", async () => {
  const fa = await openFasta(wasm, read("sample-ref.fa"), read("sample-ref.fa.fai"));
  // chr1 is 45 bases; a window hanging off its end is padded, and the row reports the zone as queried.
  const [padded] = await rows(await fa.query("chr1", 40, 50));
  assert.equal(padded.sequence, "ACGTANNNNN");
  assert.equal(Number(padded.end), 50);
  const [reversed] = await rows(await fa.query("chr1", 40, 50, { strand: "-" }));
  assert.equal(reversed.sequence, "NNNNNTACGT");
  const [outside] = await rows(await fa.query("chr1", 100, 104));
  assert.equal(outside.sequence, "NNNN");
  // The out-of-bounds policy is gone; the slice options refuse it.
  assert.throws(() => fa.table.slice("chr1", 40, 50, { strand: "+", oob: "clip" }), /unknown field `oob`/);
});

test("vcf: sites with info fields and every sample", async () => {
  assert.equal(await numRows(await vcf.query("1", 60_000, 70_000)), 2);
  assert.equal(vcf.samples.length, 3);
});

test("limit: a query stops after that many rows", async () => {
  const reads = await openBam(wasm, read("cram/reads.bam"), read("cram/reads.bam.bai"));
  const all = await numRows(await reads.query("c1", 0, 30_000));
  assert.ok(all > 3);
  assert.equal(await numRows(await reads.query("c1", 0, 30_000, { limit: 3 })), 3);
  assert.equal(await numRows(await reads.query("c1", 0, 30_000, { limit: all + 5 })), all);
});

test("discover: undeclared tags, INFO keys and attributes, through the core", async () => {
  const tags = await discover(wasm, bam, "bam");
  assert.deepEqual(tags.fields.map((f) => f.name), ["RG", "XT", "SM", "AM", "X0", "X1", "XM", "XO", "XG", "XA"], "NM and MD are declared; the rest in order of first appearance");
  assert.deepEqual(tags.fields.find((f) => f.name === "X0"), { name: "X0", type: "int", list: false });
  assert.deepEqual(tags.conflicts, []);
  const other = await openVcf(wasm, read("other.vcf.gz"), read("other.vcf.gz.tbi"));
  const info = await discover(wasm, other, "vcf");
  assert.deepEqual(info.fields, [{ name: "XX", type: "float", list: false }, { name: "FLAG", type: "bool", list: false }]);
  const attrs = await discover(wasm, gff, "gff", { regions: [["chr1", 0, 1_000_000]] });
  const names = attrs.fields.map((f) => f.name);
  assert.ok(names.includes("gene_id") && !names.includes("gene_name"), "gene_name is declared");
  assert.ok(attrs.fields.every((f) => f.type === "string"));
});

test("discover: the core's plan, with a row budget and an open end", async () => {
  // A handle that records each query the plan makes and the rows it read.
  const spy = (handle, contigs, log) => ({
    ...handle,
    contigs,
    withOptions: (changes) => {
      const view = handle.withOptions(changes);
      return { ...view, query: async (chrom, start, end, opts) => {
        const ipc = await view.query(chrom, start, end, opts);
        log.push({ chrom, end, limit: opts.limit, rows: await numRows(ipc) });
        return ipc;
      } };
    },
  });
  assert.equal(bam.indexed, true);
  let log = [];
  await discover(wasm, spy(bam, bam.contigs, log), "bam", { scanRows: 2 });
  assert.equal(log.length, 1, "the first contig holds 2 rows, so the plan stops there");
  assert.deepEqual([log[0].chrom, log[0].limit, log[0].rows], [bam.contigs[0][0], 2, 2]);
  // A contig of unknown length is read to its end, through the index.
  log = [];
  const whole = await discover(wasm, spy(bam, bam.contigs.map(([n]) => [n, null]), log), "bam");
  assert.ok(log.every((q) => q.end === Infinity && q.limit === undefined));
  assert.deepEqual(whole, await discover(wasm, bam, "bam"));
  // 0 rows reads nothing.
  log = [];
  assert.deepEqual(await discover(wasm, spy(bam, bam.contigs, log), "bam", { scanRows: 0 }), { fields: [], conflicts: [] });
  assert.equal(log.length, 0);
  // A handle without an index cannot read a contig whole, and the plan says so.
  await assert.rejects(discover(wasm, { ...bam, indexed: false }, "bam"), /cannot read the whole file/);
  // The row budget is a whole number, at least 0.
  await assert.rejects(discover(wasm, bam, "bam", { scanRows: -1 }), /rows must be a whole number/);
  await assert.rejects(discover(wasm, bam, "bam", { scanRows: 1.5 }), /rows must be a whole number/);
});

test("header: the parsed header of a bam, sam, cram, vcf and bcf, as Python's header() gives it", async () => {
  const h = bam.header();
  assert.deepEqual(h.SQ.map((sq) => [sq.SN, sq.LN]), bam.contigs);
  assert.ok(Object.keys(h).every((k) => ["HD", "SQ", "RG", "PG", "CO"].includes(k)));
  const samT = await openSam(wasm, read("sample.sam.gz"), read("sample.sam.gz.tbi"));
  assert.deepEqual(samT.header().SQ, h.SQ);
  const cram = await openCram(wasm, read("cram/reads-embed.cram"), read("cram/reads-embed.cram.crai"));
  assert.deepEqual(cram.header().SQ.map((sq) => [sq.SN, sq.LN]), cram.contigs);
  const v = vcf.header();
  assert.deepEqual(Object.keys(v), ["fileformat", "contigs", "infos", "formats", "filters", "alts", "samples", "other"]);
  assert.equal(v.infos.DP.Type, "Integer");
  assert.deepEqual(v.samples, vcf.samples);
  const bcfT = await openBcf(wasm, read("sample.bcf"), read("sample.bcf.csi"));
  // A BCF's header lines carry the IDX that bcftools adds; the rest match.
  const noIdx = (defs) => Object.fromEntries(Object.entries(defs).map(([k, { IDX, ...rest }]) => [k, rest]));
  assert.deepEqual(noIdx(bcfT.header().infos), noIdx(v.infos));
});

test("raster: depth runs, dense cells, and a bigwig rebinned through a zoom level", async () => {
  const depth = await rows(await bam.raster("chr1", 10_000, 11_000, { grid: { disjoin: true }, aggregates: ["count"], filter: "flags & 4 == 0" }));
  // A gap is a run of count 0.
  assert.equal(depth.filter((r) => r.count > 0).length, 3);
  const dense = await rows(await bam.raster("chr1", 10_000, 11_000, { ...denseGrid("chr1", 10_500, 10_700, 100), aggregates: ["count"] }));
  // `layout: "zones"`: one row per zone, its bins as lists, and a constant `bin_size`.
  assert.equal(dense.length, 1);
  assert.equal(dense[0].count.length, 2);
  assert.equal(Number(dense[0].bin_size), 100);
  assert.equal(dense[0].zone_id, undefined);
  // Bins of the level-1 reduction read level 0 by default, and level 1
  // with one record per bin. Either merge weights the records that cross
  // a bin edge, so each bin's count is rounded up: the total of 705 bases
  // gains less than one per bin that holds a record.
  const summary = { grid: { bin_size: 10_485_760 }, signal: ["value"], statistics: ["summary"] };
  for (const [minRecordsPerBin, level] of [[undefined, 0], [2, 0], [1, 1]]) {
    const viaZoom = await bw.raster("chr21", 0, 48_129_895, summary, { minRecordsPerBin });
    assert.equal(viaZoom.level, level);
    assert.equal(viaZoom.request.exact, false);
    const cells = (await rows(viaZoom)).filter((r) => Number(r.bases_covered) > 0);
    const total = cells.reduce((n, r) => n + Number(r.bases_covered), 0);
    assert.ok(total >= 705 && total <= 705 + cells.length, `total ${total} over ${cells.length} bins`);
  }
  // A grid the level's records do not nest in gives the bins asked for.
  const misaligned = await rows(await bw.raster("chr21", 0, 48_129_895, { grid: { zones: [["chr21", 0, 48_129_895]], bin_size: 6_000_000 }, signal: ["value"], statistics: ["mean", "min", "max"] }));
  assert.equal(misaligned.length, 9);
  assert.ok(misaligned.every((r, i) => Number(r.start) === 6_000_000 * i && (r.mean == null || (r.min <= r.mean && r.mean <= r.max))));
});

test("resampleSummaries: the weighted merge by default; exact: true refuses a crossing record", async () => {
  const [r0] = bw.zoomLevels;
  const { ipc } = await bw.query("chr21", 0, 48_129_895, { level: 0 });
  const req = { contigs: bw.contigs, grid: { bin_size: Math.floor(1.5 * r0) }, statistics: ["sum", "bases_covered"] };
  const weighted = await rows(resampleSummaries(wasm, ipc, req));
  assert.ok(weighted.some((r) => Number(r.bases_covered) > 0));
  assert.throws(() => resampleSummaries(wasm, ipc, { ...req, exact: true }), /misaligned/);
  // The old name is gone.
  assert.equal(wasm.merge_summaries, undefined);
});

test("kernel: removed request fields are refused, and contigs come from the zones", async () => {
  const { ipc } = await bw.query("chr21", 9_000_000, 10_000_000);
  const req = { grid: { bins: 4, zones: [["chr21", 48_129_895 - 50, 48_129_895 + 150]] }, signal: ["value"], statistics: ["mean0", "coverage_frac", "mean"] };
  // `zones`, `layout` and `orient` moved into the grid.
  for (const [k, v] of [["zones", [["chr21", 0, 10]]], ["layout", "zones"], ["orient", "strand"], ["oob", "clip"], ["empty", "omit"], ["group_by", ["strand"]], ["echo", "*"], ["length", 10], ["input_layout", "zones"], ["strand_pairs", []], ["strand_group", "strand"], ["first_row", 0]]) {
    assert.throws(() => resample(wasm, ipc, { contigs: bw.contigs, ...req, [k]: v }), /unknown field/, k);
  }
  // Without `contigs`, a zone table gives the contigs, of unknown length.
  const derived = await rows(resample(wasm, ipc, req));
  assert.equal(derived.length, 4);
  // With chr21's length, the bins past its end are empty: 0 or null, never dropped.
  const known = await rows(resample(wasm, ipc, { contigs: bw.contigs, ...req }));
  assert.deepEqual(known.map((r) => [Number(r.start), Number(r.end), r.mean0, r.coverage_frac, r.mean]).slice(1), [
    [48_129_895, 48_129_945, 0, 0, null],
    [48_129_945, 48_129_995, 0, 0, null],
    [48_129_995, 48_130_045, 0, 0, null],
  ]);
  // A grid on the contigs needs contigs.
  assert.throws(() => resample(wasm, ipc, { ...req, grid: { bins: 4 } }), /needs contigs/);
});

test("kernel: the grid decides layout, zone_id and bin", () => {
  const runsIPC = tableToIPC(tableFromArrays({
    chrom: ["c", "c"], start: BigInt64Array.from([0n, 50n]), end: BigInt64Array.from([50n, 100n]), value: Float64Array.from([1, 2]),
  }), { format: "stream" });
  const stranded = tableToIPC(tableFromArrays({
    chrom: ["c", "c"], start: BigInt64Array.from([0n, 0n]), end: BigInt64Array.from([100n, 100n]), strand: ["+", "-"],
  }), { format: "stream" });
  const contigs = [["c", 100]];
  const step = (grid) => ({ contigs, grid, signal: ["value"], statistics: ["mean"] });
  const out = (grid) => tableFromIPC(resample(wasm, runsIPC, step(grid)).ipc);
  const tag = (t) => t.schema.metadata?.get("composeq:schema") ?? null;
  // Run form: one row per bin, in zone order, a '-' zone's bins in reverse
  // genomic order, `bin` numbered in the zone's orientation.
  const runs = out({ zones: stranded, bins: 4, orient: "strand", zone_id: true, bin: true });
  assert.deepEqual(runs.schema.fields.map((f) => f.name), ["zone_id", "bin", "chrom", "start", "end", "mean"]);
  const r = runs.toArray().map((x) => [Number(x.zone_id), Number(x.start), Number(x.bin), x.mean]);
  assert.deepEqual(r, [
    [0, 0, 0, 1], [0, 25, 1, 1], [0, 50, 2, 2], [0, 75, 3, 2],
    [1, 75, 0, 2], [1, 50, 1, 2], [1, 25, 2, 1], [1, 0, 3, 1],
  ]);
  // A result has no schema label, in either layout.
  assert.equal(tag(runs), null);
  assert.equal(tag(out({ bin_size: 25 })), null);
  // Zone form: one row per zone; coords give the bins' starts and ends
  // and no bin_size; a bin_size grid has a constant bin_size.
  const zones = out({ zones: stranded, bin_size: 30, orient: "strand", layout: "zones", coords: true });
  assert.deepEqual(zones.schema.fields.map((f) => f.name), ["chrom", "start", "end", "reversed", "starts", "ends", "mean"]);
  assert.deepEqual(Array.from(zones.toArray()[1].starts, Number), [90, 60, 30, 0]);
  assert.equal(tag(zones), null);
  const sized = out({ zones: stranded, bin_size: 30, layout: "zones" });
  assert.deepEqual(sized.schema.fields.map((f) => f.name), ["chrom", "start", "end", "bin_size", "mean"]);
  // `coords` needs the zone layout.
  assert.throws(() => out({ bin_size: 10, coords: true }), /coords applies to the zone layout/);
});

test("kernel: a zone grid takes the input's contig lengths and cuts members to them", () => {
  const ipc = tableToIPC(tableFromArrays({
    chrom: ["c"], start: BigInt64Array.from([2n]), end: BigInt64Array.from([12n]),
  }), { format: "stream" });
  const req = { grid: { zones: [["c", 0, 12]], bin_size: 4 }, aggregates: ["bases_covered"] };
  const covered = (r) => tableFromIPC(r.ipc).toArray().map((x) => Number(x.bases_covered));
  const cut = rasterize(wasm, ipc, { contigs: [["c", 8]], ...req });
  assert.deepEqual([covered(cut), cut.report.clipped], [[2, 4, 0], 1]);
  const uncut = rasterize(wasm, ipc, req);
  assert.deepEqual([covered(uncut), uncut.report.clipped], [[2, 4, 4], 0]);
});

test("kernel: a zone on a contig the input lacks is an error", async () => {
  const { ipc } = await bw.query("chr21", 9_000_000, 10_000_000);
  const req = { grid: { bin_size: 10, zones: [["chr1", 0, 100]] }, signal: ["value"], statistics: ["mean"] };
  assert.throws(() => resample(wasm, ipc, { contigs: bw.contigs, ...req }), /zone 0: unknown contig "chr1"/);
  // Without the input's contigs there is nothing to check against.
  assert.equal((await rows(resample(wasm, ipc, req))).length, 10);
});

test("1-based output through the wrappers; the kernel refuses it", async () => {
  const gff1 = await openTabix(wasm, read("sample.sorted.gff.gz"), read("sample.sorted.gff.gz.tbi"), { kind: "gff3", coords: "11" });
  const gff0 = await openTabix(wasm, read("sample.sorted.gff.gz"), read("sample.sorted.gff.gz.tbi"), { kind: "gff3" });
  const t1 = tableFromIPC(await gff1.query("chr1", 497_000, 498_000));
  const [s1] = t1.toArray();
  const [s0] = await rows(await gff0.query("chr1", 497_000, 498_000));
  assert.equal(Number(s1.start), Number(s0.start) + 1);
  assert.equal(Number(s1.end), Number(s0.end));
  assert.equal(t1.schema.fields.find((f) => f.name === "start").metadata.get("composeq:base"), "1");
  const bam1 = await openBam(wasm, read("sample.bam"), read("sample.bam.bai"), { coords: "11" });
  await assert.rejects(bam1.raster("chr1", 10_000, 11_000, { grid: { bin_size: 100 }, aggregates: ["count"] }), /canonical/);
});

test("int32 positions on request", async () => {
  const t = tableFromIPC(await gff.query("chr1", 497_000, 498_000, { positions: "int32" }));
  const bits = (name) => t.schema.fields.find((f) => f.name === name).type.bitWidth;
  assert.equal(bits("start"), 32);
  assert.equal(bits("end"), 32);
});

test("withOptions: another view of an open file; a query selects columns", async () => {
  const view = bam.withOptions({ tags: [], tagsOther: false });
  const cases = [
    [view.query("chr1", 10_000, 11_000, { columns: ["chrom", "start", "end", "flags"] }), "chrom,start,end,flags", 2],
    [vcf.withOptions({ samples: null }).query("1", 60_000, 70_000, { columns: ["chrom", "start"] }), "chrom,start", 2],
    [gff.withOptions({ attributes: null, attributesOther: false }).query("chr1", 497_000, 498_000, { columns: ["type", "start"] }), "type,start", 1],
    [bed.query("chr1", 1_000_000, 2_000_000, { columns: ["name"] }), "name", 3],
  ];
  for (const [q, names, n] of cases) {
    const t = tableFromIPC(await q);
    assert.equal(t.names.join(), names);
    assert.equal(t.numRows, n);
  }
  assert.equal(typeof view.raster, "function");
});

test("fasta: a bgzipped file with its .gzi slices like the plain one", async () => {
  const plain = await openFasta(wasm, read("cram/ref.fa"), read("cram/ref.fa.fai"));
  const gz = await openFasta(wasm, read("cram/ref.fa.gz"), read("cram/ref.fa.gz.fai"), { gzi: read("cram/ref.fa.gz.gzi") });
  for (const [name, length] of plain.contigs) {
    const len = Number(length);
    for (const [s, e] of [[0, len], [Math.floor(len / 3), Math.floor(len / 2)]]) {
      const [a] = await rows(await plain.query(name, s, e));
      const [b] = await rows(await gz.query(name, s, e));
      assert.equal(b.sequence, a.sequence, `${name}:${s}-${e}`);
    }
  }
});

test("cram: 3.1 containers longer than the first request, which need more than 1 MB of stack", async () => {
  const cram = await openCram(wasm, read("cram/reads-long.cram"), read("cram/reads-long.cram.crai"), {});
  assert.equal(await numRows(await cram.query("c1", 79000, 100000)), 27);
});

test("cram: embedded and reference-based files read like the bam; a missing reference is refused", async () => {
  const reads = async (h) => (await rows(await h.query("c1", 10_000, 12_000))).map((r) => [r.name, Number(r.start), r.sequence]);
  const expected = await reads(await openBam(wasm, read("cram/reads.bam"), read("cram/reads.bam.bai"), {}));
  const embed = await openCram(wasm, read("cram/reads-embed.cram"), read("cram/reads-embed.cram.crai"), {});
  const fasta = await openFasta(wasm, read("cram/ref.fa"), read("cram/ref.fa.fai"));
  const based = await openCram(wasm, read("cram/reads.cram"), read("cram/reads.cram.crai"), { reference: fasta });
  const bare = await openCram(wasm, read("cram/reads.cram"), read("cram/reads.cram.crai"), {});
  assert.deepEqual(await reads(embed), expected);
  assert.deepEqual(await reads(based), expected);
  await assert.rejects(bare.query("c1", 10_000, 12_000), /"c1"/);
  // A reference shorter than the reads is refused, not padded with N.
  const short = await openCram(wasm, read("cram/reads.cram"), read("cram/reads.cram.crai"), { reference: { ...fasta, contigs: [["c1", 1_000]] } });
  await assert.rejects(short.query("c1", 10_000, 12_000), /outside the contig of length 1000/);
  assert.equal(based.decoding.names, "generated");
  assert.equal(based.decoding.unmapped_mapping_quality, 0);
});

const pick = (rs, keys) => rs.map((r) => keys.map((k) => (typeof r[k] === "bigint" ? Number(r[k]) : r[k])));

test("sam: the table of its bam counterpart", async () => {
  const bamT = await openBam(wasm, read("sample.bam"), read("sample.bam.bai"), { tagsOther: true });
  const samT = await openSam(wasm, read("sample.sam.gz"), read("sample.sam.gz.tbi"), { tagsOther: true });
  const keys = ["name", "chrom", "start", "end", "flags", "mapq", "sequence", "tags_other"];
  const want = await rows(await bamT.query("chr1", 0, 2_000_000));
  assert.ok(want.length > 0);
  assert.deepEqual(pick(await rows(await samT.query("chr1", 0, 2_000_000)), keys), pick(want, keys));
  assert.deepEqual(samT.contigs, bamT.contigs);
});

test("bcf: the table of its vcf counterpart", async () => {
  const opts = { samples: "*", infoFields: "*" };
  const vcfT = await openVcf(wasm, read("sample.vcf.gz"), read("sample.vcf.gz.tbi"), opts);
  const bcfT = await openBcf(wasm, read("sample.bcf"), read("sample.bcf.csi"), opts);
  const keys = ["chrom", "start", "end", "id", "ref", "alt", "qual", "filters"];
  const want = await rows(await vcfT.query("1", 0, 2 ** 29));
  assert.ok(want.length > 0);
  assert.deepEqual(pick(await rows(await bcfT.query("1", 0, 2 ** 29)), keys), pick(want, keys));
  assert.deepEqual(bcfT.samples, vcfT.samples);
});

test("vcf: an end past the index's limit reads to the end of the contig", async () => {
  const vcfT = await openVcf(wasm, read("sample.vcf.gz"), read("sample.vcf.gz.tbi"), {});
  const keys = ["chrom", "start", "end", "id", "ref", "alt"];
  const want = pick(await rows(await vcfT.query("1", 0, 2 ** 29)), keys);
  assert.ok(want.length > 0);
  // A tabix index addresses positions below 2 ** 29; a larger end is clamped.
  assert.deepEqual(pick(await rows(await vcfT.query("1", 0, 1e12)), keys), want);
  assert.deepEqual(pick(await rows(await vcfT.query("1", 0, Infinity)), keys), want);
});

test("generic tabix: a bed declared column by column matches bed9, and projects", async () => {
  const fields = [null, null, null, ["name", "string"], ["score", "string"], ["strand", "string"], ["thick_start", "i64"], ["thick_end", "i64"], ["rgb", "string"]];
  const gen = await openTabix(wasm, read("sample.bed.gz"), read("sample.bed.gz.tbi"), { kind: "generic", fields });
  const bed9 = await openTabix(wasm, read("sample.bed.gz"), read("sample.bed.gz.tbi"), { kind: "bed", schema: "bed9" });
  const keys = ["chrom", "start", "end", "name", "thick_start", "thick_end"];
  const got = await rows(await gen.query("chr1", 0, 2 ** 29));
  assert.ok(got.length > 0);
  assert.deepEqual(pick(got, keys), pick(await rows(await bed9.query("chr1", 0, 2 ** 29)), keys));
  assert.equal(got[0].rgb, "226,56,56");
  assert.equal(tableFromIPC(await gen.withOptions({ fields }).query("chr1", 0, 2 ** 29, { columns: ["name", "start"] })).names.join(), "name,start");
});

test("bigbed: a bed declaration and a projection", async () => {
  const bb = await openBbi(wasm, read("sample.bb"), { schema: "bed3+" });
  const [chrom, length] = bb.contigs[0];
  assert.equal(tableFromIPC((await bb.query(chrom, 0, length, { columns: ["chrom", "start", "rest"] })).ipc).names.join(), "chrom,start,rest");
});

test("coordinator: concurrent queries in one tile share one scan", async () => {
  const coord = new Coordinator(wasm, { prefetch: 0 });
  const [a, b] = await Promise.all([coord.query(bam, "chr1", 9_000, 12_000), coord.query(bam, "chr1", 10_000, 11_000)]);
  assert.equal(await numRows(a), 2);
  assert.equal(await numRows(b), 2);
  assert.equal(coord.stats.fetches, 1);
});

test("coordinator: a region over many tiles is one scan, and a sub-region of it none", async () => {
  const coord = new Coordinator(wasm, { prefetch: 0 });
  assert.equal(await numRows(await coord.query(bam, "chr1", 10_000, 1_000_000, { contigLength: 248_956_422 })), 3);
  assert.equal(coord.stats.fetches, 1);
  assert.equal(coord.batches.size, Math.ceil(1_000_000 / 16384));
  assert.equal(await numRows(await coord.query(bam, "chr1", 900_000, 950_000)), 1);
  assert.equal(coord.stats.fetches, 1);
});

test("coordinator: two tables opened without keys do not share tiles", async () => {
  const coord = new Coordinator(wasm, { prefetch: 0 });
  const other = await openBam(wasm, read("sample.bam"), read("sample.bam.bai"), { tags: [], tagsOther: false });
  await coord.query(bam, "chr1", 10_000, 11_000);
  assert.equal(await numRows(await coord.query(other, "chr1", 10_000, 11_000)), 2);
  assert.equal(coord.stats.fetches, 2);
});

test("coordinator: a repeated pipeline is a raster cache hit", async () => {
  const coord = new Coordinator(wasm, { prefetch: 0 });
  const steps = [{ grid: { disjoin: true }, aggregates: ["count"] }];
  const r1 = await coord.raster(bam, "chr1", 10_000, 11_000, steps, bam.contigs);
  const r2 = await coord.raster(bam, "chr1", 10_000, 11_000, steps, bam.contigs);
  assert.equal(coord.stats.rasterHits, 1);
  assert.equal(r1.ipc, r2.ipc);
});

test("coordinator: events through the pipeline, span depth then the mean per 100 bases", async () => {
  const coord = new Coordinator(wasm, { prefetch: 0 });
  const steps = [
    { position: "span", stranded: false },
    { grid: { disjoin: true }, aggregates: ["count"] },
    { ...alignedBins("chr1", 10_500, 10_700, 100), signal: ["count"], statistics: ["mean0"] },
  ];
  const cells = (await rows(await coord.raster(bam, "chr1", 10_000, 11_000, steps, bam.contigs))).map((r) => [Number(r.start), Number(r.end), Number(r.mean0.toFixed(2))]);
  assert.deepEqual(cells, [[10500, 10600, 1.05], [10600, 10700, 0.2]]);
});

test("canonicalKey: object key order does not matter, array order does, undefined is dropped", () => {
  assert.equal(canonicalKey({ b: 1, a: { d: [2, 1], c: undefined } }), canonicalKey({ a: { d: [2, 1] }, b: 1 }));
  assert.notEqual(canonicalKey({ d: [1, 2] }), canonicalKey({ d: [2, 1] }));
  assert.equal(canonicalKey({ b: 1, a: 2 }), '{"a":2,"b":1}');
});

test("coordinator: steps that differ only in property order share a raster cache entry", async () => {
  const coord = new Coordinator(wasm, { prefetch: 0 });
  await coord.raster(bam, "chr1", 10_000, 11_000, [{ grid: { disjoin: true }, aggregates: ["count"], filter: "flags & 4 == 0" }], bam.contigs);
  await coord.raster(bam, "chr1", 10_000, 11_000, [{ filter: "flags & 4 == 0", aggregates: ["count"], grid: { disjoin: true } }], bam.contigs);
  assert.equal(coord.stats.rasterHits, 1);
});

/**
 * Two views of one BAM that differ in columns, or also in another option.
 * A view's `query` selects its columns, as a direct read of the view does;
 * the coordinator's tiles are decoded with the union and projected.
 */
async function projectedViews() {
  const open = (options) => openBam(wasm, read("sample.bam"), read("sample.bam.bai"), options);
  const narrowColumns = ["chrom", "start", "end", "flags"];
  const selecting = (h, columns) => Object.assign(h, { query: ((q) => (c, s, e, o = {}) => q(c, s, e, { columns: o.columns ?? columns, ...o }))(h.query) });
  const wide = Object.assign(await open({}), { projection: { base: "bam", columns: null } });
  const narrow = Object.assign(selecting(await open({}), narrowColumns), { projection: { base: "bam", columns: narrowColumns } });
  const other = Object.assign(selecting(await open({ tagsOther: true }), narrowColumns), { projection: { base: "bam+tags", columns: narrowColumns } });
  return { wide, narrow, other };
}

test("coordinator: a tile decoded with more columns serves a request for fewer", async () => {
  const { wide, narrow } = await projectedViews();
  const coord = new Coordinator(wasm, { prefetch: 0 });
  await coord.query(wide, "chr1", 0, 1_100_000);
  const fetches = coord.stats.fetches;
  for (const [start, end] of [[0, 1_100_000], [10_000, 11_000]]) {
    const got = tableFromIPC(await coord.query(narrow, "chr1", start, end));
    const want = tableFromIPC(await narrow.query("chr1", start, end));
    assert.deepEqual(got.names, want.names);
    assert.deepEqual(got.toArray(), want.toArray());
  }
  assert.equal(coord.stats.fetches, fetches, "no new scan");
});

test("coordinator: once a wider request has been seen, new tiles decode the union for every consumer", async () => {
  const { wide, narrow } = await projectedViews();
  const coord = new Coordinator(wasm, { prefetch: 0 });
  // A narrow tile cannot serve the wider request, which decodes its own.
  await coord.query(narrow, "chr1", 10_000, 11_000);
  const got = tableFromIPC(await coord.query(wide, "chr1", 10_000, 11_000));
  assert.equal(coord.stats.fetches, 2);
  assert.deepEqual(got.names, tableFromIPC(await wide.query("chr1", 10_000, 11_000)).names);

  // A new region asked by the narrow view decodes all columns, and the wide view reuses it.
  const narrowRows = tableFromIPC(await coord.query(narrow, "chr1", 940_000, 950_000));
  assert.deepEqual(narrowRows.toArray(), tableFromIPC(await narrow.query("chr1", 940_000, 950_000)).toArray());
  await coord.query(wide, "chr1", 940_000, 950_000);
  assert.equal(coord.stats.fetches, 3);
});

test("coordinator: views that differ in another option never share tiles", async () => {
  const { wide, other } = await projectedViews();
  const coord = new Coordinator(wasm, { prefetch: 0 });
  await coord.query(wide, "chr1", 10_000, 11_000);
  await coord.query(other, "chr1", 10_000, 11_000);
  assert.equal(coord.stats.fetches, 2);
});

test("coordinator: neighboring tiles are prefetched once nothing is pending", async () => {
  const coord = new Coordinator(wasm, { prefetch: 1 });
  await coord.query(bam, "chr1", 20_000, 30_000);
  coord.prefetch(bam, "chr1", 20_000, 30_000);
  // Outside a browser the queue drains on a short timer.
  await new Promise((resolve) => setTimeout(resolve, 100));
  assert.equal(coord.stats.prefetched, 2);
  const fetches = coord.stats.fetches;
  await coord.query(bam, "chr1", 0, 40_000);
  assert.equal(coord.stats.fetches, fetches, "the neighbors are cached");
});

test("budget: one LRU order across owners; pinned bytes count and stay", async () => {
  const { MemoryBudget } = await import("../src/budget.js");
  const budget = new MemoryBudget({ maxBytes: 100 });
  const evicted = [];
  const owner = (name) => ({ evict: (key) => evicted.push(`${name}:${key}`) });
  const a = owner("a"), b = owner("b");
  budget.pin(a, "index", 30);
  budget.charge(a, 1, 20);
  budget.charge(b, 1, 20);
  budget.charge(a, 2, 20);
  budget.touch(a, 1);
  // 30 pinned + 80 charged: the least recently used, b:1, goes.
  budget.charge(b, 2, 20);
  assert.deepEqual(evicted, ["b:1"]);
  assert.equal(budget.bytes, 90);
  // An entry larger than what is left evicts everything else but the pin.
  budget.charge(b, 3, 70);
  assert.deepEqual(evicted, ["b:1", "a:2", "a:1", "b:2"]);
  assert.equal(budget.bytes, 100);
});

test("budget: range caches and a coordinator share one cap; an evicted block is fetched again", async () => {
  const { MemoryBudget } = await import("../src/budget.js");
  const { RangeSource } = await import("../src/ranges.js");
  // A 145 KB BAM over 30 kb, in small blocks and tiles, under a cap smaller than the file.
  const budget = new MemoryBudget({ maxBytes: 120_000 });
  let requests = 0;
  const counted = (buf) => { const get = bufferRange(buf); return (s, e) => { requests++; return get(s, e); }; };
  const data = new RangeSource(counted(new Uint8Array(readFileSync(new URL("cram/reads.bam", fixtures)))), { blockSize: 4096, budget });
  const index = new RangeSource(bufferRange(new Uint8Array(readFileSync(new URL("cram/reads.bam.bai", fixtures)))), { budget });
  const t = await openBam(wasm, data, index, {});
  const coord = new Coordinator(wasm, { prefetch: 0, budget, tileBases: 2048 });
  for (let start = 0; start < 30_000; start += 6000) {
    assert.ok((await numRows(await coord.query(t, "c1", start, start + 6000, { contigLength: 30_000 }))) > 0);
    assert.ok(budget.bytes <= budget.maxBytes, `${budget.bytes} over the cap`);
  }
  assert.ok(coord.batches.size < 15, "some tiles were evicted");
  assert.ok(index.whole, "the index is pinned");

  // Some block of the file has been evicted; reading it again fetches it again.
  const blocks = Math.ceil(145_268 / data.blockSize);
  const gone = Array.from({ length: blocks }, (_, b) => b).find((b) => !data.cache.has(b));
  assert.notEqual(gone, undefined, "a block was evicted");
  const before = requests;
  assert.equal((await data.blocks(gone * data.blockSize, (gone + 1) * data.blockSize)).length, 1);
  assert.equal(requests, before + 1);
});

test("runScan: a block asked for again in a later step is added again", async () => {
  // A scan that drops its bytes after the first step and asks for them again.
  const asks = [[0, 100], [0, 100]];
  const given = [];
  const scan = {
    step: () => (asks.length ? Float64Array.from(asks.shift()) : new Float64Array()),
    add: (offset, bytes) => given.push([offset, bytes.length]),
    finish: () => new Uint8Array(),
    free: () => {},
  };
  await runScan(scan, new RangeSource(bufferRange(new Uint8Array(100))));
  assert.deepEqual(given, [[0, 100], [0, 100]]);
});

test("bigwig: a source that answers half of each range fails a zoom walk rather than looping", async () => {
  // The scans of a JS host pass no file size, so a short answer marks the
  // end of the file; a walk that needs bytes past it must fail, not ask
  // again. Halve only after opening, so that the opening reads in full.
  const file = new Uint8Array(readFileSync(new URL("partition/multi.bw", fixtures)));
  const full = bufferRange(file);
  let halve = false;
  const getRange = async (s, e) => {
    const bytes = await full(s, e);
    return halve ? bytes.subarray(0, Math.floor(bytes.length / 2)) : bytes;
  };
  // The block cache answers a block it holds without calling getRange, so
  // the cap counts the requests of the scan, one per step.
  const capped = () => {
    const src = new RangeSource(getRange);
    const fetchRanges = src.fetchRanges.bind(src);
    src.steps = 0;
    src.fetchRanges = (...args) => {
      if (++src.steps > 100) throw new Error("the scan asked more than 100 times");
      return fetchRanges(...args);
    };
    return src;
  };
  // A zoom level: opening warms the cache with the base R-tree, but not
  // with a zoom level's, so the walk of a zoom level fetches its nodes.
  const whole = async (t) => {
    let n = 0;
    for (const [name, length] of t.contigs) n += await numRows(await t.query(name, 0, length, { level: 0 }));
    return n;
  };
  assert.ok((await whole(await openBbi(wasm, capped()))) > 0, "reads in full");
  const src = capped();
  const t = await openBbi(wasm, src);
  halve = true;
  await assert.rejects(whole(t), /the file ends at byte/);
  assert.ok(src.steps <= 100);
});

test("slice: the kernel's 1 bp zone-form resample without zone_id or bin_size", async () => {
  const zones = [
    ["chr21", 9_486_500, 9_486_530],
    ["chr21", 10_392_610, 10_392_625],
    ["chr21", -5, 10],
    ["chr21", 48_129_890, 48_129_900],
  ];
  const { ipc } = await bw.query("chr21", 0, 48_129_895);
  const expected = await rows(resample(wasm, ipc, { contigs: bw.contigs, grid: { zones, bin_size: 1, layout: "zones", zone_id: true }, signal: ["value"], statistics: ["value"] }));
  const sliced = await rows(slice(wasm, ipc, { contigs: bw.contigs, zones, signal: ["value"] }));
  assert.deepEqual(sliced, expected.map(({ zone_id: _id, bin_size: _w, ...r }) => r));
  assert.deepEqual(expected.map((r) => Number(r.zone_id)), [0, 1, 2, 3]);
  assert.ok(expected.every((r) => Number(r.bin_size) === 1));
  // Past the contig, a zone's elements are null.
  assert.ok(sliced[2].value.slice(0, 5).every((v) => v == null));
  assert.ok(sliced[3].value.slice(5).every((v) => v == null));
  // A zone on a contig the input lacks is named by its row in the table.
  assert.throws(() => slice(wasm, ipc, { contigs: bw.contigs, zones: [...zones, ["nope", 0, 5]], signal: ["value"] }), /zone 4: unknown contig/);
});

test("resample: a strand dict reads each input on the zones of its strand", async () => {
  const runs = (rows) => {
    const t = tableFromArrays({
      chrom: rows.map((r) => r[0]),
      start: BigInt64Array.from(rows, (r) => BigInt(r[1])),
      end: BigInt64Array.from(rows, (r) => BigInt(r[2])),
      value: Float64Array.from(rows, (r) => r[3]),
    });
    return tableToIPC(t, { format: "stream" });
  };
  const plus = runs([["c", 0, 100, 1]]);
  const minus = runs([["c", 0, 100, 2]]);
  const zonesTable = tableToIPC(
    tableFromArrays({ chrom: ["c", "c", "c"], start: BigInt64Array.from([0n, 20n, 40n]), end: BigInt64Array.from([10n, 30n, 50n]), strand: ["+", "-", "+"] }),
    { format: "stream" },
  );
  const req = { grid: { zones: zonesTable, bins: 2, orient: "strand", zone_id: true }, signal: ["value"], statistics: ["mean"] };
  const out = await rows(resample(wasm, { "+": plus, "-": minus }, req));
  assert.deepEqual(out.map((r) => [Number(r.zone_id), r.mean]), [[0, 1], [0, 1], [1, 2], [1, 2], [2, 1], [2, 1]]);
  // A zone on neither strand is refused.
  const unstranded = tableToIPC(tableFromArrays({ chrom: ["c"], start: BigInt64Array.from([0n]), end: BigInt64Array.from([10n]), strand: ["."] }), { format: "stream" });
  assert.throws(() => resample(wasm, { "+": plus, "-": minus }, { ...req, grid: { ...req.grid, zones: unstranded } }), /zone 0: a strand dict needs every zone on \+ or -/);
});

test("merge: a disjoin depth joins into runs, and drops gaps on request", async () => {
  const reads = tableToIPC(
    tableFromArrays({ chrom: ["c", "c", "c"], start: BigInt64Array.from([0n, 5n, 20n]), end: BigInt64Array.from([10n, 15n, 30n]) }),
    { format: "stream" },
  );
  const depth = rasterize(wasm, reads, { contigs: [["c", 40]], grid: "disjoin", aggregates: ["count"] });
  const spans = (rs) => rs.map((r) => [Number(r.start), Number(r.end), Number(r.count)]);
  assert.deepEqual(spans(await rows(merge(wasm, depth.ipc))), [[0, 5, 1], [5, 10, 2], [10, 15, 1], [15, 20, 0], [20, 30, 1], [30, 40, 0]]);
  assert.deepEqual(spans(await rows(merge(wasm, depth.ipc, { dropGaps: true }))), [[0, 5, 1], [5, 10, 2], [10, 15, 1], [20, 30, 1]]);
  const zf = rasterize(wasm, reads, { contigs: [["c", 40]], grid: { bins: 2, layout: "zones" }, aggregates: ["count"] });
  assert.throws(() => merge(wasm, zf.ipc), /merge takes a run-form result/);
});

test("alignedBins aligns to the contig and, given its length, ends there", () => {
  assert.deepEqual(alignedBins("c", 15, 95, 10), { grid: { zones: [["c", 10, 100]], bin_size: 10 } });
  assert.deepEqual(alignedBins("c", 15, 95, 10, 97), { grid: { zones: [["c", 10, 97]], bin_size: 10 } });
  assert.deepEqual(alignedBins("c", 15, 95, 10, 200), { grid: { zones: [["c", 10, 100]], bin_size: 10 } });
});
