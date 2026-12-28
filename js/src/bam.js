import { RangeSource } from "./ranges.js";
import { openFile } from "./open.js";
import { withRaster } from "./raster.js";
import { runScan } from "./scan.js";

/**
 * Open a BAM for region queries.
 * @param {typeof import("../wasm/oxbow_wasm.js")} wasm  the initialized module
 * @param {RangeSource|Function} data  a RangeSource or a getRange function for the BAM
 * @param {RangeSource|Function} [index]  the same for the .bai/.csi; without
 *   one, only a whole scan works
 * @param {{tags?: [string, string][]|false|null, tagsOther?: boolean|"*"|string[]|{exclude: string[]}|null, coords?: "01"|"11", blockSize?: number}} [opts]
 *   `tags` declares the tags to type, each `[tag, SAM type]` or
 *   `{name, type, list}` in the common form (`type` one of `"string"`,
 *   `"int"`, `"float"`, `"bytes"`); no header declares them, and `tagsOther`
 *   gathers the rest as text. `[]` (the default) keeps the `tags` column
 *   with no fields, and `null` or `false` leaves it out. A query's
 *   `columns` names the columns to build, in that order.
 *   `coords` is `"01"` (canonical, the default) or `"11"` (1-based output:
 *   starts one greater and labeled `composeq:base = "1"`).
 *   The handle's `withOptions(changes)` gives a second view of the file
 *   (a depth track and a pileup, say) that shares the parsed index and the
 *   byte cache; `changes` replace the named options.
 */
export async function openBam(wasm, data, index, { tags = [], tagsOther = false, coords = "01", blockSize } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  const opened = await openFile(wasm, "bam", src, { index });
  const options = { tags, tagsOther, coords };
  return bamHandle(wasm, (o) => opened.bam_table(o), options, src);
}

/**
 * Open a bgzipped SAM with its tabix or CSI index, into the same schema as
 * a BAM and under the same options. A SAM header declares no tags, so
 * `tags` lists them or `tagsOther` gathers them.
 * @param {typeof import("../wasm/oxbow_wasm.js")} wasm  the initialized module
 * @param {RangeSource|Function} data  the `.sam.gz`
 * @param {RangeSource|Function} index  its `.tbi` or `.csi`
 * @param {Parameters<typeof openBam>[3]} [opts]
 */
export async function openSam(wasm, data, index, { tags = [], tagsOther = false, coords = "01", blockSize } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  const opened = await openFile(wasm, "sam", src, { index });
  const options = { tags, tagsOther, coords };
  return bamHandle(wasm, (o) => opened.sam_table(o), options, src);
}

/** A handle over the table `make(options)` makes from the opened file. */
function bamHandle(wasm, make, options, src) {
  const table = make(options);
  const contigs = table.contigs();
  return withRaster(wasm, {
    table,
    contigs,
    /** Whether an index is in use, so that a locus is read through it. */
    indexed: table.has_index(),
    schemaIpc: () => table.schema_ipc(),
    /**
     * The parsed header, in pysam's `to_dict()` layout: `HD` an object,
     * `SQ`, `RG` and `PG` arrays of objects, `CO` an array of strings, each
     * only when the header has such lines. `SQ`'s `LN` is a number.
     */
    header: () => JSON.parse(table.header_json()),
    /**
     * The compressed bytes a query of `[start, end)` would read, estimated
     * from the index before anything is fetched; undefined when the format
     * cannot tell.
     */
    estimateBytes: (chrom, start, end) => table.estimate_bytes(chrom, start, end),
    /** Arrow IPC bytes for the records overlapping `[start, end)` of `chrom`. */
    query: (chrom, start, end, { signal, ...opts } = {}) => runScan(table.scan(chrom, start, end, opts), src, { signal }),
    /** The same file under other options, sharing the parsed index and the byte cache. */
    withOptions: (changes) => bamHandle(wasm, make, { ...options, ...changes }, src),
  }, contigs);
}
