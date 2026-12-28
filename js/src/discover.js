/**
 * Discover the keys a file uses but does not declare: SAM tags, VCF INFO
 * keys, or GFF and GTF attributes. The core's discovery reads the table's
 * catch-all column; this function opens a view of the file with the
 * catch-all on and runs the core's plan of reads, each a query with only
 * that column selected.
 *
 * The core plans which records are read. By default (`scanRows: null`)
 * every contig is read whole, in the order of `handle.contigs`, which
 * reads every record the index can reach; the unplaced records of an
 * alignment file are not read. With `scanRows: n`, the contigs are read in
 * the same order until `n` records have been read. A contig whose length
 * the file does not give is read to its end (an open end, `Infinity`).
 * `regions` reads some loci instead, as `[chrom, start, end]` triples,
 * 0-based and half-open. It is a list of probes, not a restriction: the
 * loci are read one after another, in the order given, and a locus that is
 * listed twice is read twice. Reading a record twice does not change which
 * keys are found, but with `scanRows` its records count twice toward `n`.
 *
 * The handle must have an index: without one, the core's plan raises
 * "this host cannot read the whole file".
 *
 * @param {object} wasm the initialized wasm module
 * @param {{contigs: [string, number|null][], indexed?: boolean, withOptions: (changes: object) => object}} handle
 *   a handle from `openBam`, `openSam`, `openCram`, `openVcf`, `openBcf` or `openTabix` (GFF or GTF)
 * @param {"bam"|"sam"|"cram"|"vcf"|"bcf"|"gff"|"gtf"} format the format the handle was opened as
 * @param {{regions?: [string, number, number][], scanRows?: number|null, signal?: AbortSignal}} [opts]
 * @returns {Promise<{fields: {name: string, type: string, list: boolean}[], conflicts: {name: string, types: string[]}[]}>}
 *   a declaration for each key in the common form, in the order the keys
 *   were first seen, and the keys seen with more than one type, which no
 *   declaration can hold
 */
export async function discover(wasm, handle, format, { regions, scanRows = null, signal } = {}) {
  const d = new wasm.Discovery(format);
  try {
    const column = d.column;
    const option = column.replace(/_([a-z])/g, (_, c) => c.toUpperCase());
    const probe = handle.withOptions({ [option]: true });
    // JS reads loci only: it has no whole-file or unplaced scan yet.
    const host = { indexed: handle.indexed ?? true, whole: false, unplaced: false };
    d.plan(handle.contigs, scanRows, host, regions ?? null);
    for (let p = d.next_probe(); p != null; p = d.next_probe()) {
      const { chrom, start, end, limit } = JSON.parse(p);
      const opts = { columns: [column], signal };
      if (limit != null) opts.limit = limit;
      d.add_ipc(await probe.query(chrom, start, end ?? Infinity, opts));
    }
    return JSON.parse(d.finish());
  } finally {
    d.free();
  }
}
