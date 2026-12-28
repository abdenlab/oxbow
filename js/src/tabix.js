import { RangeSource } from "./ranges.js";
import { openFile, followUp } from "./open.js";
import { runScan } from "./scan.js";

/**
 * Open a tabix-indexed BED, GFF3, GTF, or any other text of intervals
 * (`kind: "generic"`), for region queries.
 * @param {any} wasm the initialized module
 * @param {RangeSource|Function} data the bgzip file
 * @param {RangeSource|Function} index the .tbi or .csi
 * @param {{kind: "bed"|"gff3"|"gtf", schema?: string, standard?: number, rest?: boolean,
 *          fields?: ([string, string]|{name: string, type: string, list?: boolean})[],
 *          attributes?: (string|[string, "string"|"list"])[]|null, keys?: (string|[string, string])[],
 *          attributesOther?: boolean|"*"|string[]|{exclude: string[]}|null, coords?: "01"|"11",
 *          chromColumn?: number, startColumn?: number, endColumn?: number, zeroBased?: boolean,
 *          commentPrefix?: string, blockSize?: number}} opts
 *   For BED, `schema` ("bed6", "bed3+", "bed6+2", or a named set such as
 *   "narrowPeak") or the older `standard` and `rest`, and `fields`: further
 *   typed attribute columns, `[name, type]` with an exact type ("f32",
 *   "Int32", "uint", "i64[]") or `{name, type, list}` in the common form;
 *   for GFF3/GTF, `attributes` (or `keys`) to type, each `"key"` (one
 *   value, a string), `["key", "list"]` (every value, an array) or
 *   `{name, type: "string", list}` in the common form, and
 *   `attributesOther` for the catch-all. `[]` keeps the `attributes`
 *   column with no keys, and `null` (the default) or `false` leaves it
 *   out.
 *   For `"generic"`, `fields` declares the columns in order, each
 *   `[name, type]` with an exact type or `{name, type, list}`, and `null`
 *   skips a column. `chromColumn`, `startColumn` and `endColumn` (1-based,
 *   as a tabix header stores them), `zeroBased` and `commentPrefix` default
 *   to what the index records.
 *   `coords` is `"01"` (canonical, the default) or `"11"` (1-based output:
 *   starts one greater and labeled `composeq:base = "1"`).
 *   The handle's `withOptions(changes)` gives another view of the file that
 *   shares the parsed index and the byte cache; `changes` use the table's
 *   option names (`schema`, `fields`, `attributes`, `attributesOther`,
 *   `coords`). A query's `columns` names the columns to build.
 */
export async function openTabix(wasm, data, index, { kind, schema, standard = 3, rest = true, fields = [], attributes, keys, attributesOther = true, chromColumn, startColumn, endColumn, zeroBased, commentPrefix, coords = "01", blockSize } = {}) {
  const src = data instanceof RangeSource ? data : new RangeSource(data, { blockSize });
  const format = kind === "generic" ? "tabix" : kind;
  const opened = await openFile(wasm, format, src, { index });
  let options, make;
  if (kind === "bed") {
    options = { schema: schema ?? `bed${standard}${rest ? "+" : ""}`, fields, coords };
    make = (o) => opened.bed_table(o);
  } else if (kind === "generic") {
    options = { fields, chromColumn, startColumn, endColumn, zeroBased, commentPrefix, coords };
    make = (o) => opened.generic_table(o);
  } else {
    options = { attributes: attributes ?? keys ?? null, attributesOther, coords };
    make = (o) => opened.gxf_table(o);
  }
  // GFF3/GTF directives: the lines before the first
  // feature, a follow-up opening of the file's start.
  const directives = kind === "gff3" || kind === "gtf" ? await followUp(opened.directives(), src) : undefined;
  return tabixHandle(make, options, src, directives);
}

function tabixHandle(make, options, src, directives) {
  const table = make(options);
  return {
    table,
    contigs: table.contigs(),
    /** Whether an index is in use, so that a locus is read through it. */
    indexed: table.has_index(),
    /** GFF3/GTF only: the directive lines before the first feature, in file order. */
    directives,
    schemaIpc: () => table.schema_ipc(),
    /**
     * The compressed bytes a query of `[start, end)` would read, estimated
     * from the index before anything is fetched; undefined when the format
     * cannot tell.
     */
    estimateBytes: (chrom, start, end) => table.estimate_bytes(chrom, start, end),
    query: (chrom, start, end, { signal, ...opts } = {}) => runScan(table.scan(chrom, start, end, opts), src, { signal }),
    /** The same file under other options, sharing the parsed index and the byte cache. */
    withOptions: (changes) => tabixHandle(make, { ...options, ...changes }, src, directives),
  };
}
