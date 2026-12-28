import { tableFromIPC } from "@uwdata/flechette";
import { RangeSource } from "./ranges.js";
import { openFile } from "./open.js";
import { withRaster } from "./raster.js";
import { runScan } from "./scan.js";

/**
 * Open a CRAM with its `.crai` for region queries, into the same schema as a
 * BAM. A file that stores its reference, or was written without one, reads
 * with no reference. A reference-based file needs `reference`, a handle
 * from `openFasta` on the FASTA it was written against: each query fetches
 * from it only the windows its slices cover. Decoding holds a buffer the
 * length of each contig a query touches, so this suits small genomes in
 * the browser; a slice that needs bases no reference supplies is an error
 * that names the contig.
 * @param {typeof import("../wasm/oxbow_wasm.js")} wasm  the initialized module
 * @param {RangeSource|Function} data  a RangeSource or a getRange function for the CRAM
 * @param {RangeSource|Function} index  the same for the .crai
 * @param {{tags?: [string, string][]|false|null, tagsOther?: boolean|"*"|string[]|{exclude: string[]}|null, coords?: "01"|"11", blockSize?: number, reference?: object}} [opts]
 *   The options `openBam` takes, and `reference`. The handle's
 *   `withOptions(changes)` gives another view of the file that shares the
 *   parsed index, the byte cache and the reference. Its `decoding` states
 *   what this decoder gives that a BAM read would not:
 *   `{decoder, names: "generated", md_nm: "as stored", cigar: "M",
 *   unmapped_mapping_quality: 0}`.
 */
export async function openCram(wasm, data, index, { tags = [], tagsOther = false, coords = "01", blockSize, reference } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  const opened = await openFile(wasm, "cram", src, { index });
  const options = { tags, tagsOther, coords };
  return cramHandle(wasm, (o) => opened.cram_table(o), options, src, reference);
}

const encoder = new TextEncoder();

/** The bases of `windows` from an `openFasta` handle, as the scan takes them. */
async function fetchWindows(reference, windows, signal) {
  // A slice past its contig is padded with N, which the decoder must not
  // read as bases: a window past the reference's contig means the
  // reference is not the CRAM's, so it is refused here. The core checks
  // no MD5.
  const lengths = new Map((reference.contigs ?? []).map(([name, length]) => [name, length]));
  for (const [contig, start, end] of windows) {
    const n = lengths.get(contig);
    if (n != null && (Number(start) < 0 || Number(end) > Number(n))) {
      throw new Error(`the reference: window ${contig}:${start}-${end} is outside the contig of length ${n}`);
    }
  }
  return Promise.all(
    windows.map(async ([contig, start, end]) => {
      const t = tableFromIPC(await reference.query(contig, start, end, { signal }));
      return [contig, start, encoder.encode(t.toArray()[0].sequence)];
    }),
  );
}

function cramHandle(wasm, make, options, src, reference) {
  const table = make(options);
  const contigs = table.contigs();
  return withRaster(wasm, {
    table,
    contigs,
    /** Whether an index is in use, so that a locus is read through it. */
    indexed: table.has_index(),
    /** What this decoder gives that a BAM read would not. */
    decoding: JSON.parse(wasm.CramTable.decoding()),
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
    query: async (chrom, start, end, { signal, ...opts } = {}) => {
      const windows = reference ? table.reference_windows(chrom, start, end) : [];
      const bases = windows.length ? await fetchWindows(reference, windows, signal) : undefined;
      return runScan(table.scan(chrom, start, end, opts, bases), src, { signal });
    },
    /** The same file under other options, sharing the parsed index, the byte cache and the reference. */
    withOptions: (changes) => cramHandle(wasm, make, { ...options, ...changes }, src, reference),
  }, contigs);
}
