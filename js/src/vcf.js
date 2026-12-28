import { RangeSource } from "./ranges.js";
import { openFile } from "./open.js";
import { runScan } from "./scan.js";

/**
 * Open a bgzip VCF with its tabix/CSI index.
 * @param {{infoFields?: "*"|string[]|{exclude: string[]}|null, infoOther?: boolean|"*"|string[]|{exclude: string[]}|null, samples?: "*"|string[]|{exclude: string[]}|null,
 *          genotypeFields?: "*"|string[]|{exclude: string[]}|null, formatOther?: boolean|"*"|string[]|{exclude: string[]}|null,
 *          genotypeLayout?: "field"|"sample"|"field_struct"|"sample_struct",
 *          coords?: "01"|"11", blockSize?: number}} [opts]
 *   `"*"` is every key the header declares, a list these (a `[name, number, type]`
 *   entry, or `{name, type, list}` in the common form with `type` one of
 *   `"string"`, `"int"`, `"float"`, `"bool"`, declares one the header does
 *   not), `{exclude: [...]}` every declared key but those. `[]` keeps the
 *   column with no keys, and `null` or `false` leaves it out. Genotypes are
 *   emitted when both `samples` and `genotypeFields` are given; `samples:
 *   []` keeps them with no samples, and `null` (the default) leaves them
 *   out. `infoOther` and `formatOther` offer the catch-alls: `true` or
 *   `"*"` for every undeclared key, a list for those keys, or
 *   `{exclude: [...]}` for every undeclared key but those.
 *   `genotypeLayout` is `"field"` (`genotypes`, one list per FORMAT key; the
 *   default), `"sample"` (`samples`, one struct per sample), or a
 *   struct-by-sample form of either.
 *   `coords` is `"01"` (canonical, the default) or `"11"` (1-based output:
 *   starts one greater and labeled `composeq:base = "1"`).
 *   The handle's `withOptions(changes)` gives another view of the file that
 *   shares the parsed index and the byte cache.
 */
export async function openVcf(wasm, data, index, { infoFields = "*", infoOther = false, samples = null, genotypeFields = "*", formatOther = false, genotypeLayout = "field", coords = "01", blockSize } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  const opened = await openFile(wasm, "vcf", src, { index });
  const options = { infoFields, infoOther, samples, genotypeFields, formatOther, genotypeLayout, coords };
  return vcfHandle((o) => opened.vcf_table(o), options, src);
}

/**
 * Open a BCF with its CSI index, into the same schema as a VCF and under
 * the same options.
 * @param {any} wasm the initialized module
 * @param {RangeSource|Function} data the `.bcf`
 * @param {RangeSource|Function} index its `.csi`
 * @param {Parameters<typeof openVcf>[3]} [opts]
 */
export async function openBcf(wasm, data, index, { infoFields = "*", infoOther = false, samples = null, genotypeFields = "*", formatOther = false, genotypeLayout = "field", coords = "01", blockSize } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  const opened = await openFile(wasm, "bcf", src, { index });
  const options = { infoFields, infoOther, samples, genotypeFields, formatOther, genotypeLayout, coords };
  return vcfHandle((o) => opened.bcf_table(o), options, src);
}

function vcfHandle(make, options, src) {
  const table = make(options);
  return {
    table,
    contigs: table.contigs(),
    /** Whether an index is in use, so that a locus is read through it. */
    indexed: table.has_index(),
    samples: table.samples(),
    schemaIpc: () => table.schema_ipc(),
    /**
     * The parsed header: `{fileformat, contigs, infos, formats, filters,
     * alts, samples, other}`, as Python's `header()` gives it. `contigs`,
     * `infos`, `formats`, `filters` and `alts` are keyed by ID; `other` is
     * an array of `[key, value]` pairs.
     */
    header: () => JSON.parse(table.header_json()),
    /**
     * The compressed bytes a query of `[start, end)` would read, estimated
     * from the index before anything is fetched; undefined when the format
     * cannot tell.
     */
    estimateBytes: (chrom, start, end) => table.estimate_bytes(chrom, start, end),
    query: (chrom, start, end, { signal, ...opts } = {}) => runScan(table.scan(chrom, start, end, opts), src, { signal }),
    /** The same file under other options, sharing the parsed index and the byte cache. */
    withOptions: (changes) => vcfHandle(make, { ...options, ...changes }, src),
  };
}
