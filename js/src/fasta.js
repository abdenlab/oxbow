import { RangeSource } from "./ranges.js";
import { openFile } from "./open.js";
import { runScan } from "./scan.js";

/**
 * Open an indexed FASTA; `index` is the `.fai`, and `gzi` the `.gzi` of a
 * bgzipped FASTA (as `samtools faidx` writes it). A query past a contig's
 * end is padded with `N`.
 */
export async function openFasta(wasm, data, index, { gzi, blockSize } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  const opened = await openFile(wasm, "fasta", src, { fai: index, gzi });
  if (gzi != null && JSON.parse(opened.info()).companions.gzi == null) {
    throw new Error("openFasta: a .gzi was given, but a .gzi is read only for a bgzipped FASTA with its .fai");
  }
  const table = opened.fasta_table();
  const contigs = table.contigs();
  return {
    table,
    contigs,
    /** A query's one row is the slice itself, so tiles are queried one by one. */
    coalesce: false,
    /**
     * One slice row as Arrow IPC bytes: the zone
     * (`chrom`, `start`, `end`, as queried), `reversed`, and `sequence` as
     * a string, padded with `N` past the contig and reverse complemented
     * for `strand: "-"`.
     */
    query(chrom, start, end, { signal, strand = "+" } = {}) {
      return runScan(table.slice(chrom, start, end, { strand }), src, { signal });
    },
  };
}
