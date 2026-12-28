# oxbow-duckdb

An experiment, not released: oxbow's tables as DuckDB table functions, through DuckDB's C API v2 and
the `duckdb-neo` crate. It reads what `oxbow-datafusion` reads, in the
same way.

```sql
LOAD 'oxbow.duckdb_extension';
SELECT count(*) FROM read_bam('reads.bam')
WHERE chrom = 'chr1' AND start < 1000000 AND "end" > 900000;
```

## Functions

| Function | Format | Named parameters beyond the common ones |
|---|---|---|
| `read_bam(path)` | BAM | `index` (default: the first of `path.bai`, `path.csi`, and `path` with `.bam` replaced by `.bai` or `.csi`) |
| `read_sam(path)` | SAM, plain, gzipped or bgzipped | `index` (a bgzipped file's tabix or CSI index; default `path.tbi` or `path.csi`) |
| `read_cram(path)` | CRAM that embeds its reference or needs none (an external reference cannot be given yet) | `index` (default `path.crai`) |
| `read_vcf(path)` | VCF | `index` (default: `path.tbi`, else `path.csi`) |
| `read_bcf(path)` | BCF | `index` (default: `path.csi`) |
| `read_bed(path)` | BED | `index` (default: `path.tbi`, else `path.csi`) |
| `read_gff(path)` | GFF3 | `index`, as for BED |
| `read_gtf(path)` | GTF | `index`, as for BED |
| `read_tabix(path)` | any tab-delimited file of loci | `index`, as for BED; `options` must declare the fields |
| `read_bigwig(path)` | bigWig | `zoom`: a zoom level, from 0, the finest; the base level without it. A bigBed is an error. |
| `read_bigbed(path)` | bigBed | `zoom`, as for bigWig. A bigWig is an error. |
| `read_fasta(path)` | FASTA, one row per sequence | `index` (the `.fai`; default `path.fai`), `gzi` (default `path.gzi`) |
| `read_fastq(path)` | FASTQ, plain or gzipped | none |

Every function also takes:

- `options`: the JSON of the format's declaration, as the oxbow Python
  classes build it (`coords`, `tags`, `info_fields`, `samples`, `fields`,
  ...). `columns` is not an option: the query's own columns are the ones
  decoded;
- `batch_size`: rows per batch the core decodes;
- `min_partition_bytes`: the smallest share of the file one worker gets
  (4 MiB by default; `0` splits as finely as the index allows);
- `regions`: the declared region, as a region string or a list. A
  `VARCHAR` is one region string, 1-based and closed as samtools reads
  it, such as `'chr1:1-1,000'`. A `VARCHAR[]` holds region strings, such
  as `['chr1:1-1,000', 'chr2']`. A list of structs holds 0-based half-open
  intervals, such as `[{'chrom': 'chr1', 'start': 0, 'end': 1000}]`; the
  fields `chrom`, `start` and `end` are found by name, in any order, and
  other fields are ignored. The positions may be of any integer type, and
  a NULL `end` runs to the end of the contig. The
  region is the union of the items: items that overlap or repeat read
  their records once, in file order, and an empty list reads no rows.
  Filters on the locus then apply to the declared records, and read no
  others. A file without an index is read whole once, and its records are
  checked against the region;
- `partitions`: the most parts the file is cut into for the threads (by
  default, DuckDB's thread count).

An `index` that is named must exist; `index := 'none'` reads the file without
one. A FASTA's `gzi` is read only for a bgzipped file with its `.fai`; a
`gzi` named for any other FASTA is an error. Each function opens its file
through oxbow's registry: the format's own opening says which bytes and
which companions it needs, and an index that the file's encoding cannot
use (a plain BED's, say) is not read.

An opened file is kept for later calls, so that a query, or a view queried
again, does not fetch the header and the index again. The process keeps the
16 files used most recently, each found by its format, its path, the
`index` and `gzi` named, and its size. DuckDB's file system gives no time of
last change, so a file replaced by another of the same size is read through
the old file's header and index.

## How it reads

- **Filters choose the parts of the file read.** Predicates on `chrom`,
  `start` and `end` (comparisons, `IN`, `BETWEEN`, `AND`, `OR`) go to the
  index. None is accepted, so DuckDB applies every filter to the rows; the
  predicate only decides what is read. Coordinates follow the table's
  `coords`, 0-based or 1-based.
- **Projection pushdown.** Only the queried columns are decoded.
- **Parallel scans.** The core splits the file by its index (and, for
  bigWig and bigBed, by the R-tree, read as deep as needed); DuckDB's
  workers, up to its `threads` setting, take the partitions. The regions of
  a partition are read together.
- **DuckDB's file system.** Local paths, and with `httpfs` loaded `s3://`,
  `https://` and the rest, with DuckDB's own settings and secrets.
- **No copy into DuckDB.** The core's Arrow batches are imported through the
  Arrow C Data Interface, and DuckDB's chunks reference their buffers.

## Building

```sh
python make_extension.py        # build/oxbow.duckdb_extension
```

The script runs `cargo build --release` and appends the metadata footer that
DuckDB checks. The extension uses the unstable part of DuckDB's C API (the
filter callback and the global init), so it is marked `C_STRUCT_UNSTABLE`
and loads only in the DuckDB version it was built for, v2.0.1. DuckDB loads
it only with unsigned extensions allowed (`duckdb -unsigned`, or
`allow_unsigned_extensions` in a client's config).

## Testing

```sh
uv venv -p 3.12 .venv
uv pip install -p .venv/bin/python "duckdb==2.0.1" pyarrow pytest -e ../../python/oxbow
python make_extension.py
.venv/bin/python -m pytest tests
OXBOW_NETWORK=1 .venv/bin/python -m pytest tests -k s3   # reads from S3
```

The tests compare every format with oxbow's own reads of the same file.

## From Python

The Python package does not use this extension: its `to_duckdb` gives DuckDB
the records through Arrow. `tests/relation.py` opens a data source of the
package through the extension, with the same path, options and index.

`OXBOW_DEBUG=1` prints each scan's locus predicate and number of parts.
