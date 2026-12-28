# The oxbow Python API contract

This page states how the public Python API of `oxbow` behaves. It is
written to become the user documentation, and the tests check the code
against it. Where the code and this page disagree, the code is wrong or this
page is out of date: the disagreement is a bug to fix, and is listed under
"Known departures" at the end.

Each section is marked **Decided** or **Proposed**. A decided section has
been agreed by the maintainer. A proposed section still needs agreement.
Every section is decided as of 2026-12-22.

## 1. Readers

**Decided.**

A reader is an immutable description of a read over one opened file. There
is one reader class per format: `BamFile`, `SamFile`, `CramFile`, `VcfFile`,
`BcfFile`, `BedFile`, `GffFile`, `GtfFile`, `IntervalFile`, `BigWigFile`,
`BigBedFile`, `FastaFile` and `FastqFile`. `BigWigFile.zoom(k)` and
`BigBedFile.zoom(k)` return a `BbiZoom`, which is a reader of one zoom level.
`zoom(k)` is the only way to make one; `BbiZoom` is exported as a type for
annotations, and its constructor is not public. A zoom reader keeps the
regions declared on the file, since they name the same places. `zoom(k)` on
a partition raises `ValueError`, as the builders do.

The BED and bigBed layout (`bed_schema=` and `fields=`) is set only in the
constructor for now. Builders for it are deferred.

A reader is constructed as `Cls(source, index=None, *, <declarations>,
coords="01", batch_size=4096)`.

- `source` is a path, a URL, `bytes`, a seekable binary file object, or an
  `oxbow.io.Source`. A URL whose scheme is `file`, in any case and with or
  without `//`, names a local file: its path is percent-decoded, and its
  host must be empty or `localhost`. A `file:` URL that holds a `?` or `#`
  is refused, since a URL ends its path there; write them in a file name
  as `%3F` and `%23`. The constructor raises `ValueError` for a refused
  URL.
- A source that reports no size (the `size` of an `oxbow.io` adapter is
  `None`) must answer every range in full, up to the end of the file. A
  reader takes a short answer from such a source as the end of the file,
  so a source that answers short anywhere else gives wrong results
  without an error. With a size, an answer of the wrong length raises
  `ValueError` (section 7). The adapters that may report no size are an
  `oxbow.io.RangeFunction` made without `size`, an `oxbow.io.FileLike` or
  `oxbow.io.Opener` whose file object cannot seek to its end, an
  `oxbow.io.FsspecFile` whose filesystem cannot give the size, and an
  object with its own `read_ranges` method, which returns one buffer per
  range.
- `index` names the index file. With `None`, the reader looks for the index
  beside the file. With `False`, it does not look. A format that has no
  index has no `index` parameter.
- `coords` chooses the coordinates of the output (section 5). A format that
  has no coordinates has no `coords` parameter.
- Opening a file reads its header and its index, and nothing else, unless a
  declaration asks for discovery (section 2).

Every declaration that the constructor takes can also be set by a builder
of the same name, `with_<name>`, which accepts the same values. The
catch-all columns of section 2 are the exception: they are declared only
through a builder's `undeclared=` argument, and no constructor takes
`undeclared=`.

Every reader has these members:

| Member | Value |
|---|---|
| `schema` | the `pa.Schema` of the output; equal to `read().schema`, field metadata included |
| `columns` | the column names of `schema` |
| `contigs` | a list of `(name, length)` pairs; `length` is `None` where the file does not record it |
| `has_index` | whether an index is in use; always `True` for bigWig, bigBed and `BbiZoom`, whose index is built in, and always `False` for FASTQ |
| `batch_size` | the default number of rows per batch; read-only |
| `metadata()` | what the file itself records: a dict with a `"header"` entry, the header parsed into a dict, and an `"index"` entry, what the index records; each entry is present where the file has one |

Some formats have more members, each with one meaning:

| Member | Readers | Value |
|---|---|---|
| `header` | SAM, BAM, CRAM, VCF, BCF | the header as text |
| `header_samples` | VCF, BCF | the sample names that the header lists |
| `header_info_defs`, `header_format_defs` | VCF, BCF | the INFO or FORMAT keys that the header declares, as `(key, Number, Type)` tuples in header order; the builders accept this list as a declaration |
| `unplaced` | SAM, BAM, CRAM | the number of unplaced reads that the index counts, or `None` where the index does not count them or there is no index; a CRAI never counts them |
| `kind` | bigWig, bigBed | `"bigwig"` or `"bigbed"` |
| `zoom_levels` | bigWig, bigBed | the resolution of each zoom level, in bases |
| `level_for(bin_size, *, min_records_per_bin=2)` | bigWig, bigBed | the coarsest zoom level whose reduction is at most `bin_size / min_records_per_bin`, or `None` when no level is that fine or `bin_size` is not a positive finite number. `bin_size` need not be whole, and a `min_records_per_bin` that is not a positive finite number is a `ValueError`. This is the core's rule, which JS also uses. For a grid `g`, `level_for(g.bin_size)` names the level for its bins. Merge the level with `resample_summaries`, whose default weights a record that crosses a bin, since a level's records need not lie inside the bins |
| `auto_sql` | bigWig, bigBed | the autoSql declaration as the file holds it, or `None` |
| `decoding` | CRAM | how the CRAM decoder's output differs from BAM's, as a dict |

Each fact has one home. A fact that code uses is a property. Everything else
that the file records is in `metadata()`, which is a method because the
header can be large. There is no `info` property, and the status of each
companion file is not part of the API: when a reader cannot use an index
that it looked for, it warns.

### Reference: the keys of metadata()

This reference records what the code does, and changes no rule above. The
test `test_documented_metadata_keys` in `python/oxbow/tests/test_metadata.py`
reads this table and checks it against `metadata()` on every reader of the
test catalog, so the table and the code cannot disagree.

The table lists the keys of `metadata()["header"]` and
`metadata()["index"]` for each reader. "Absent" means that the entry is not
in the dict at all. An absent entry is never an empty dict. Without an index,
the `"index"` entry is absent, and the `"header"` entry does not change.

| Reader | `"header"` keys | `"index"` keys |
|---|---|---|
| `BamFile` | `HD`, `SQ`, `RG`, `PG`, `CO`, each when the header has such lines | absent |
| `SamFile` | `HD`, `SQ`, `RG`, `PG`, `CO`, each when the header has such lines | `format`, `zero_based`, `chrom_column`, `start_column`, `end_column`, `comment_prefix`, `skip_lines` |
| `CramFile` | `HD`, `SQ`, `RG`, `PG`, `CO`, each when the header has such lines | absent |
| `VcfFile` | `fileformat`, `contigs`, `infos`, `formats`, `filters`, `alts`, `samples`, `other` | `format`, `zero_based`, `chrom_column`, `start_column`, `end_column`, `comment_prefix`, `skip_lines`, `unplaced` |
| `BcfFile` | `fileformat`, `contigs`, `infos`, `formats`, `filters`, `alts`, `samples`, `other` | `unplaced` |
| `BedFile` | absent | `format`, `zero_based`, `chrom_column`, `start_column`, `end_column`, `comment_prefix`, `skip_lines`, `unplaced` |
| `IntervalFile` | absent | `format`, `zero_based`, `chrom_column`, `start_column`, `end_column`, `comment_prefix`, `skip_lines`, `unplaced` |
| `GffFile` | `directives` | `format`, `zero_based`, `chrom_column`, `start_column`, `end_column`, `comment_prefix`, `skip_lines`, `unplaced` |
| `GtfFile` | `directives` | `format`, `zero_based`, `chrom_column`, `start_column`, `end_column`, `comment_prefix`, `skip_lines`, `unplaced` |
| `BigWigFile` | `kind`, `version`, `field_count`, `defined_field_count`, `uncompress_buf_size`, `full_data_offset`, `full_index_offset`, `zoom_levels`, `total_summary`, `auto_sql`, `chrom_count` | absent |
| `BigBedFile` | `kind`, `version`, `field_count`, `defined_field_count`, `uncompress_buf_size`, `full_data_offset`, `full_index_offset`, `zoom_levels`, `total_summary`, `auto_sql`, `chrom_count` | absent |
| `BbiZoom` | `kind`, `version`, `field_count`, `defined_field_count`, `uncompress_buf_size`, `full_data_offset`, `full_index_offset`, `zoom_levels`, `total_summary`, `auto_sql`, `chrom_count` | absent |
| `FastaFile` | absent | one entry for each sequence, by name, with the keys `length`, `offset`, `line_bases`, `line_width` |
| `FastqFile` | absent | absent |

The SAM header keys are the types of the header's lines: `HD` is a dict,
`SQ`, `RG` and `PG` are lists of dicts, and `CO` is a list of strings. The
index keys `format` to `skip_lines` are the fields of a tabix header, and
`unplaced` is the number of unplaced records that the index counts. For
SAM, BAM and CRAM, that count is the `unplaced` property instead. A
`BbiZoom` gives the header of its file.

The SAM and VCF header entries are the header as the core parses it with
noodles. Inside each line, the standard fields come first, then the others
in file order. In a SAM header, a line's identifying tag comes first (`VN`
in `HD`, `SN` and then `LN` in `SQ`, `ID` in `RG` and `PG`), `LN` is an int,
and every other value is the header's text. A BAM whose header text has no
`@SQ` lines gives `SQ` from its binary reference list, as pysam does. In a
VCF header, `contigs`, `infos`, `formats`, `filters` and `alts` are keyed
by ID; a contig's `length` is an int, and every other value is a string,
`IDX` included. `other` holds one `(key, value)` pair for each remaining
`##` line. The pairs of one key are grouped where that key first appears.
A structured value is a dict with `ID` first.

### Type annotations

The package ships its type annotations and marks itself as typed
(`py.typed`), so a type checker reads them. The names to annotate with are
in the submodule `oxbow.typing`, as in `from oxbow.typing import
SourceLike`, the way NumPy keeps its own in `numpy.typing`. They are not in
the `oxbow` namespace. Each is a real object at runtime, so
`typing.get_type_hints` resolves an annotation in user code that uses one.

oxbow's own modules import these names at runtime, from private modules
that import no optional library, so `typing.get_type_hints` resolves
oxbow's own signatures too. `import oxbow` still does not load
`oxbow.typing`. The types of the optional libraries, such as
`pandas.DataFrame`, are different: the modules import them only for type
checkers, under `TYPE_CHECKING`, so that a library is imported only when
the method that needs it runs. So `typing.get_type_hints` on one of
oxbow's own functions raises `NameError` when the function's annotations
name such a type, as `to_pandas` does. The names that can be missing are
`pd`, `pl`, `dd`, `duckdb`, `AbstractFileSystem` and `ObjectStore`. Given
those modules and classes as `localns`, `get_type_hints` resolves every
public signature. A tool that reads annotations at runtime, such as
`sphinx-autodoc-typehints`, needs that `localns` for those signatures
only.

| Name | What it describes |
|---|---|
| `SourceLike` | a file as a constructor takes it: a path, a URL, bytes, a binary file object, an `oxbow.io` adapter, or an `(fsspec filesystem, path)` pair |
| `SeekableReader` | a binary file object with `read`, `seek` and `tell`, as `oxbow.io.FileLike` and `oxbow.io.Opener` take it |
| `SourceKnobs` | the four settings of an `oxbow.io` adapter, as keywords |
| `TableLike` | a table in any form that `pyarrow.table()` reads |
| `ArrowStreamExportable` | an object with `__arrow_c_stream__`, such as a pyarrow table, batch or reader, or a Polars or pandas frame |
| `Interval` | a `(chrom, start, end)` tuple, 0-based and half-open |
| `RegionLike` | one argument to `union`: a region string, an `Interval`, a `Region`, a table of intervals, or a list or iterator of these. A tuple is not a collection, so pyright refuses `("chr1", "chr2")` and `("chr1", "0", "10")`, as the runtime does |
| `RegionDecl` | what `with_regions` takes (section 5): a `RegionLike`, `Unplaced` or `None` |
| `Contigs` | the `contigs=` of `ox.grid` and `ox.disjoin`: `(name, length)` pairs or a mapping |
| `FieldDecl` | a declaration in the common form, `{"name": ..., "type": ..., "list": ...}` (section 2) |
| `Exclude` | an exclusion, `{"exclude": [...]}` (section 2) |
| `Selection` | a selection of keys by name, as `undeclared=` and `samples=` take it (section 2) |

Counts and lists of names are annotated with the types that the runtime
takes. A count, such as `batch_size`, `limit`, the `n` and `min_bytes` of
`with_partitions`, or `partition(i)`, is a `SupportsIndex`, so a NumPy
integer is accepted as well as an `int`. So are the `bins` and
`bin_size` of `ox.grid`. Two integer arguments are annotated `int` only,
because the runtime refuses a NumPy integer there: the column numbers and
`skip_lines` of `IntervalFile`, and the `size` of
`oxbow.io.RangeFunction`. A list of names
given to a kernel function, such as `signal=` or `statistics=`, is a string
or any iterable of strings, so a NumPy array of names is accepted. A
selection, an exclusion and `columns=` take a list, a tuple or a NumPy array
of names. They do not take a bare
string, which the runtime refuses or reads as a list of characters, so
their type is not `Sequence[str]`: a string is a `Sequence[str]`. The
NumPy array in these types is a protocol, because numpy is not a
dependency, and it has a known limit: the checker accepts any NumPy
array, but only a 1-d array of strings works at runtime. A 0-d array,
such as `np.array("DP")`, or an array of numbers is refused when the call
runs.

A dict written in the call, such as `with_tags([{"name": "NM", "type":
"int"}])`, matches `FieldDecl` or `Exclude`. A dict kept first in a
variable does not, because the checker infers a plain `dict` for it.
Annotate such a variable with the name: `decl: FieldDecl = {"name": "NM",
"type": "int"}`.

## 2. Keyed columns and selections

**Decided.**

A keyed column is a struct column whose fields are keys chosen from the
file. The keyed columns are:

| Format | Column | Declared by |
|---|---|---|
| SAM, BAM, CRAM | `tags` | `tags=` |
| VCF, BCF | `info` | `info_fields=` |
| VCF, BCF | `genotypes` | `samples=` and `genotype_fields=` |
| GFF, GTF | `attributes` | `attributes=` |
| all of the above | `tags_other`, `info_other`, `attributes_other`; for FORMAT keys, an `other` field inside `genotypes` | `undeclared=` in a builder |

A catch-all gathers, as a map, the keys that the records hold and that the
declaration does not name. Only a builder declares a catch-all:
`with_tags(undeclared=)` sets `tags_other`, `with_attributes(undeclared=)`
sets `attributes_other`, `with_info_fields(undeclared=)` sets `info_other`,
and `with_samples(undeclared=)` sets the `other` field inside `genotypes`.
The constructors take no `undeclared=`. VCF and BCF would need two such
arguments, and keeping the catch-alls in the builders gives every format the
same rule.

### Selection values

A declaration takes one selection value. A key selection accepts the same
values in the constructor and in the builder.

| Value | Meaning for a key selection | Meaning for `undeclared=` |
|---|---|---|
| `False` | The column is left out. | The column is left out. |
| `True` | The column is included, with the format's automatic choice of keys (below). | Every key not declared is gathered. |
| `"*"` | Every key that the header declares. This raises `ValueError` where the header declares none (SAM tags, GFF and GTF attributes). | Every key not declared is gathered. |
| a list | Exactly these keys, in this order. | Only these keys are gathered. |
| `{"exclude": [...]}` | Every key the header declares, except these. | Every key not declared, except these, is gathered. |
| `[]` | The column is included as a struct with no fields. For `samples` and `genotype_fields`, see below. | — |
| `ox.discover(n)` | The keys found in the first `n` records, read when the reader is made. With an index, the first `n` records are the records of each contig in the order of `contigs`, then the unplaced records of a BAM or CRAM file, read through the index. Without an index, they are the first `n` records of the file. For VCF and BCF INFO, the keys the header declares and the keys found. `n=-1` reads the whole file. Only `tags`, `attributes` and `info_fields` take this value; `samples` and `genotype_fields` raise `TypeError`. | — |

Any other value raises `TypeError`. This includes `None`, which would be
ambiguous between "no keys" and "the default", and a string other than
`"*"`, which would be ambiguous between one key and a list of characters.
The message says what to write instead: `False` to leave the column out, or
`["NM"]` for one key.

The entries of a list depend on the format. A SAM tag needs a type, so it is
written `{"name": "NM", "type": "int"}`, or as a tuple with the SAM type
code, `("NM", "i")`. A VCF key can be written by name alone, and takes its
type from the header.

For VCF and BCF, `samples=[]` and `genotype_fields=[]` keep the genotype
columns in the declared `genotype_layout`, with no samples or no FORMAT
fields. In the default `field` layout, `genotypes` always keeps
`sample_id` as its first field. So
`samples=[]` gives `sample_id` and one field for each FORMAT key, each an
empty list in every row, and `genotype_fields=[]` gives `sample_id` alone.
The column has the same type whether or not any sample is selected.

### The automatic choice

`True` asks for the format's automatic choice of keys:

| Declaration | `True` means |
|---|---|
| `tags` (SAM, BAM, CRAM) | `ox.discover(1024)` |
| `attributes` (GFF, GTF) | `ox.discover(1024)` |
| `info_fields` (VCF, BCF) | `"*"` |
| `samples` (VCF, BCF) | `"*"` |
| `genotype_fields` (VCF, BCF) | `"*"` |

`ox.discover(1024)` reads up to 1,024 records when the reader is made. To
read more or fewer, pass `ox.discover(n)`.

### Defaults

In the constructor, every key selection defaults to `False`. A reader made with no declarations returns only the fixed columns
of its format. Keyed columns are opt-in.

`genotype_fields` is the exception: it defaults to `True`, because it
chooses the fields within the `genotypes` column and has no effect until
`samples` selects at least one sample. With `genotype_fields=False`, the
`genotypes` column is left out.

In a builder, the key selection defaults to `True` and `undeclared=`
defaults to `False`. So `bam.with_tags()` turns tags on with the automatic
choice, and `vcf.with_info_fields()` turns INFO on with every declared key.

## 3. Builders

**Decided.**

- A reader never changes. Every `with_*` method returns a new reader that
  shares the opened file.
- A builder replaces its whole group of declarations. An argument that is
  not given takes the builder's default, not the reader's current value.
  For example, `bam.with_tags(undeclared="*").with_tags([("NM", "i")])`
  has no `tags_other` column, because the second call resets `undeclared`
  to `False`.
- A declaration property, such as `bam.tags`, returns the current
  declaration in one form, a list of `{"name", "type", "list"}` dicts, or
  `False`. The builder accepts that form back. `samples` is the one
  exception to the dict form: samples have no type, so it returns a list of
  sample names, or `False`.
- `with_regions` and `with_partitions` follow the same rule: each call
  replaces the previous regions or partitions.
- A partition, which `partition(i)` returns, accepts no builder. Every
  `with_*` call on a partition raises `ValueError`.
- `batch_size` cannot be changed on a reader. To change it, pass
  `batch_size=` to `scan`, `read` or a conversion.

The BED and bigBed declaration of the record layout (for example `"bed6+3"`
or `"autosql"`) is named `bed_schema`, so that it does not clash with the
`schema` property.

## 4. Reading

**Decided.**

- In `FastaFile.slices()`, the number of zones (requested intervals) per
  batch is `zones_per_batch`. Everywhere else in the API, `batch_size`
  counts rows.
- `scan()` returns a `pa.RecordBatchReader`, and `read()` returns a
  `pa.Table`. Both take only keyword arguments: `columns=None`,
  `batch_size=None` and `limit=None`. Neither takes a region; regions are
  declared with `with_regions`.
- `batch_size=None` means the reader's `batch_size`. Every batch has at most
  `batch_size` rows.
- `columns` lists the columns to read, in order. `columns=[]` gives a table
  with the right number of rows and no columns. An unknown or repeated
  column name raises `ValueError`.
- `limit` returns the first `limit` rows of the full read.
- The eager conversions, `to_pandas` and `to_polars(lazy=False)`, take the
  same three keywords. The lazy conversions, `to_polars(lazy=True)` and
  `to_dask`, take `batch_size`, and leave column selection to the engine.
  Engine-specific keywords come after these.
- Every conversion reads the declared regions, split as declared by
  `with_partitions`. `to_duckdb` is the exception: it reads them serially.
- `to_duckdb` gives DuckDB the records through Arrow. It takes `con` and
  `name`. Only the columns that a query uses are decoded, and a filter does
  not narrow the read.
- `with_partitions(n)` makes at most `n` partitions of the placed records.
  An alignment file whose index counts unplaced reads gets one more
  partition, which holds them, because the index cannot estimate their size
  and a partition of their own lets them be read in parallel.
- The partitions of a reader, read in order, hold the rows of `read()`
  exactly once. Within the partitions, contigs come in the order that the
  header lists them. In a file sorted by coordinate, which the header
  declares, this is the order of `read()`.
- `partition(i)` and `zoom(k)` take a negative index counted from the end,
  as a Python sequence does. An index out of range raises `IndexError`.
- The result of a lazy Polars query, with any filter pushed down, equals the
  result of the same filter applied to `read()`.
- Every reader can be pickled, including a partition and a `BbiZoom`.

### Reference: what a lazy Polars query reads

This reference records what the code does, and changes no rule above. The
tests in `python/oxbow/tests/test_polars.py` and `python/oxbow/tests/test_pushdown.py`
check it, and the Notes of `DataSource.to_polars` give the same account.

A LazyFrame reads only the columns that the query uses, and applies every
filter to the rows read. It turns the filter's bounds on `chrom`, `start`
and `end` into a region. The bounds understood are comparisons of `start`
or `end` with an integer literal, on either side, `is_between` on them with
integer bounds, `chrom == "name"`, casts of these columns, and `&` and `|`
of these. Any other filter does not narrow the read. When the bounds name
only contigs that a complete contig list (section 5) does not hold, nothing
is read. On a file without an index, the bounds read the whole file, with
no warning. The bounds become a region only when no regions are declared,
the reader is not a partition, the format makes partitions (CRAM does not),
and the query takes no row limit before the filter. Declared regions are
read as declared. A partition, the unplaced records and a CRAM file are read
as one stream. A query without a row limit is read in partitions on
`threads` threads when `threads` is greater than 1. By default, each
partition holds about 16 MiB of compressed data. A `with_partitions`
declaration sets the partitions instead: an `n` alone has no minimum size,
and a `min_bytes` alone has no limit on the number.

## 5. Regions and coordinates

**Decided.**

A region is written in one of three forms:

- A string `"chrom"`, `"chrom:start"` or `"chrom:start-end"`. The
  coordinates are 1-based and closed, and may contain commas. The start
  must be at least 1, and the end must be at least the start.
- A tuple `(chrom, start, end)`. The coordinates are 0-based and half-open.
  `start` is an integer of at least 0; NumPy integers are accepted and
  `bool` is not. `end` is an integer of at least `start`, or `None` for the
  end of the contig.
- A `Region`, as returned by `ox.union(...)`. `Region` is exported as a
  type. Its constructor is not public: `ox.Region(...)` raises `TypeError`
  and names `ox.union(...)` as the way to make one.

A contig name that contains `:`, such as an HLA allele in GRCh38, must be
written in the tuple form.

A region selects the records that overlap it: a record overlaps
`[start, end)` when the record starts before `end` and ends after `start`.
So a zero-length region `(chrom, p, p)` is valid and selects no records,
as in htslib and pysam. A single base is `(chrom, p, p + 1)`, or
`"chrom:q-q"` with `q = p + 1`.

A record of no length, such as a BED insertion with `start == end`, counts
as the one base at its start, as in htslib. So it overlaps a region that
holds that base.

A zero-length region is dropped when the `Region` is made, so two regions
that cover the same bases are equal. Its contig is therefore not checked:
`bam.with_regions(("chrZ", 5, 5))` reads no rows and raises nothing, even
where `chrZ` is not a contig of the file.

A table of intervals is anything that `pa.table()` accepts, with `chrom`,
`start` and `end` columns in 0-based half-open coordinates. A null `end`
is an open end, as `None` is in the tuple form, so `ox.union(r.to_arrow())`
equals `r`. A null `chrom` or a null `start` raises `ValueError`. A table whose `start` field is labeled 1-based (as
`read()` labels it under `coords="11"`) raises `ValueError` wherever a table
of intervals is taken.

- `with_regions(x)` reads the records that overlap the union of the
  intervals in `x`. Each record is returned once, in file order: the order
  of the file's contigs, then position. `x` is a region string, a tuple, a
  `Region`, a table of intervals, or a list of any of these.
- `ox.union(*items)` returns the same union as a `Region` value, for reuse,
  comparison and `to_arrow()`. It is never required: `with_regions(x)` and
  `with_regions(ox.union(x))` read the same records.
- A list is not read item by item. Items that overlap or repeat are merged,
  so their records are read once, and no error is raised. The order of the
  items does not change the result.
- A tuple is always one `(chrom, start, end)` interval, and never a
  collection. A tuple that does not have the form `(chrom, start, end)`,
  with a `str` chrom and `int` coordinates, raises `TypeError`, and the
  message says that a collection of regions is a list, a table or a
  `Region`. So `("chr1", "0", "10")`, `("chr1", "chr2")` and a tuple of
  `(chrom, start, end)` tuples all raise `TypeError`. A tuple of the right
  form with bad coordinate values, such as `("chr1", -1, 10)` or
  `("chr1", 10, 5)`, raises `ValueError`, as any bad interval does. The union of two
  contigs is `["chr1", "chr2"]`.
- `ox.unplaced()` selects the unplaced reads of an alignment file. It is
  passed on its own: it cannot be an item of a list, and `"*"` cannot be an
  item of a union.

A query that returns the records of each region separately, so that a
record that overlaps two regions is returned once for each, is not part of
this contract yet.

`FastaFile.sequence(region, *, strand="+")` takes one region
in any of these forms, as a single argument: `fa.sequence(("chr1", 0, 10))`
or `fa.sequence("chr1:1-10")`. A `Region` passed to it must hold one
interval. It returns a string with one character per base of the region,
and each base outside the contig is `N`; with `strand="-"`, the string is
the reverse complement, so the padding past the contig's end comes first.
`FastaFile.slices` pads the same way.

Every method that takes a region accepts these forms, and checks them when
it is called: a bad coordinate raises `ValueError`. A contig is checked as
the next subsection says.

`coords` sets the coordinates of the output only. With `"01"` (the default),
`start` is 0-based and intervals are half-open. With `"11"`, `start` is
1-based, intervals are closed, and the `start` field is labeled so that the
kernel and `with_regions` can refuse it.

### Contigs that the file does not list

A reader's contig list is `contigs`: the contigs that the file's header or
its index names. The list is **complete** when every record of the file is
known to lie on a listed contig. That is the case in exactly two situations:

- The format stores each record's contig as an ID into a dictionary in the
  file, so a record cannot name any other contig. These formats are BAM,
  CRAM, BCF, bigWig and bigBed.
- An index is in use. An index is built from the records, so it lists every
  contig that has records. Where the index names a contig that the header
  leaves out, the contig is added to `contigs` after the header's contigs,
  with an unknown length. A contig that the header lists and the index does
  not stays in `contigs`; it has no records.

A header written as text is not trusted. So the contig list of SAM, VCF,
BED, GFF, GTF or `IntervalFile`, read without an index, is not complete,
even where the header lists contigs.

A query names a contig `c`, either in an explicit region (`with_regions`,
`FastaFile.sequence`) or in a filter that a query engine pushes down
(Polars, DataFusion). The result depends on the list:

| | Explicit region | Pushed-down filter |
|---|---|---|
| `c` is listed | The records on `c`. A contig that the header lists and the index does not has no records, so the result is empty. | The same. |
| `c` is not listed, and the list is complete | `ValueError` ("unknown contig") when the region is declared. No record can lie on `c`. | No rows, and no error. |
| `c` is not listed, and the list is not complete | The whole file is scanned, and the records on `c` are kept, with the warning for a read without an index. | The read is not narrowed by contig. The engine applies the filter to every row. |

An explicit region names a place, so a contig that cannot exist is treated
as a mistake. A filter is a condition, so a contig that cannot exist simply
matches nothing.

A list that is not complete only arises without an index, and without an
index every read scans the whole file. So these rules never make a read
more expensive.

Without an index, every format that can read regions reads them by scanning
the whole file, and warns. A reader of a text format does not refuse a
record whose contig its header leaves out. Such a record is read without a
warning, and its contig is added to the `chrom` dictionary when it is met.

## 6. Kernel functions

**Decided.**

The kernel functions are `rasterize`, `resample`, `resample_summaries`,
`slice`, `merge`, `events`, `filter` and `with_column`. The first three take a grid,
which decides the bins and the shape of the result; each call decides only
the input and what to compute.

```python
ox.rasterize(data, *, grid, aggregates, stream=False)
ox.resample(data, *, grid, statistics, signal=(), stream=False)
ox.resample_summaries(data, *, grid, statistics, exact=False, stream=False)
ox.slice(data, zones, *, signal=(), orient=None, stream=False)
ox.merge(bins, *, drop_gaps=False, stream=False)
```

### The grid

A grid is made by one of three calls:

- `ox.grid(zones, *, bins=None, bin_size=None, edges=None, orient=None)`
  lays bins on each row of a zone table. Exactly one of `bins`,
  `bin_size` and `edges` is given. `bins=n` gives `n` bins of near-equal
  width. `bin_size=w` gives bins of width `w` from the zone's start, and
  the last one may be shorter. `edges` names a list column of the zone
  table that holds each zone's bin edges. `orient` is optional and is
  described below.
- `ox.grid(contigs=..., bins=n)` or `ox.grid(contigs=..., bin_size=w)`
  makes each contig one zone, from 0 to its length. Every length must be
  known. This form takes no `edges` and no `orient`.
- `ox.disjoin(table, zones=None, *, contigs=None, orient=None)` cuts each
  zone at the starts and ends of the rows of `table` inside it. Without
  zones, each contig is a zone that ends at its length in `contigs`, or
  else at the last end of `table`'s rows on it. When `contigs` is not
  given and `table` is an oxbow reader whose contig list is complete
  (section 5), the reader's contigs are used, and a zone on a contig the
  reader lacks raises `ValueError` before the reader is read. An oxbow
  reader is read whole.

A zone is checked when the grid is made, and an error names the zone's
row. `orient` names the zone table's strand column. A strand is `"+"`,
`"-"`, `"?"`, `"."` or null; a `-` zone has its bins numbered from its
genomic end, and the other values are read in genomic order.

A grid is immutable. Its methods return a new grid with the same bins:

| Method | Result |
| --- | --- |
| `as_runs()` | run form, one row per bin; the default |
| `as_zones(coords=False)` | zone form, one row per zone; with `coords=True`, each row also lists its bins' coordinates |
| `with_zone_id()` | results start with `zone_id`: the zone's row in the zone table, or the contig's position on a grid without zones |
| `with_bin()` | run-form results have `bin` after `zone_id`: the bin's number within its zone, from 0, in the zone's orientation |

`zone_id` and `bin` are kept by `as_runs()` and `as_zones()`, and for a
run-form grid `g`, `g.as_zones().as_runs()` is the same grid as `g`.
Together, `zone_id` and `bin` are a key of a run-form result, so results
over one grid are joined on them. Zone form has no `bin` column.

`g.to_arrow()` returns the grid as a table in its layout: a result over
the grid without its statistic columns, with the same rows, the same other
columns in the same order. In run form
it has one row per bin, and in zone form one row per zone. `g.bin_size` is the bin
size of a `bin_size` grid, and the smallest bin width of any other grid;
it raises `ValueError` on a disjoin grid and on a grid with no bins. The
`repr` of a grid names its cut, its zones or contigs, its orientation, its
layout and its key columns, such as `Grid(bins=4, 2 zones, zones,
zone_id)`. `Grid` is a type for `isinstance` and annotations; calling it
raises `TypeError`. A copy of a grid is the grid itself. A grid does not
pickle, and two grids are equal only when they are the same object.

### Contigs

A grid on a zone table needs no contig lengths, and a zone is laid as
given: no zone is clipped, dropped or refused for lying past its contig. A
bin wholly outside its contig is an ordinary empty bin: `count`,
`bases_covered`, `sum`, `sum_squares`, `nan_count`, `mean0` and
`coverage_frac` are 0, and `mean`, `min`, `max`, `std` and `value` are
null. A bin that crosses the contig's start or end is computed from the
bases inside it, and `mean0` and `coverage_frac` divide by the bin's full
width. Members are cut to their contig where its length is known: on a
grid on the contigs, on a disjoin whose contigs have lengths, whether given
as `contigs=` or taken from a reader, and on any grid when `data` is an
oxbow reader whose contig list is complete.

One check remains. When `data` is an oxbow reader whose contig list is
complete (section 5, "Contigs that the file does not list"), a zone on a
contig that the list lacks raises `ValueError` before anything is read,
and the grid takes the contig lengths it does not know from the list. An
input with no contig list, such as an in-memory table, is not checked.

Input rows on a contig that the grid does not have are dropped. On a grid
on the contigs, and on a disjoin without zones that has a contig list, they
are counted as `unknown_contig`. On any other grid, a row on a contig that
no zone names lies in no zone, and it is not counted.

### Output

Every bin is in the output, empty or not. A caller who wants only the
covered bins filters the result, such as with `ox.filter(t, "count >
0")`. The output schema depends only on the grid, the call and the input's
schema, never on the data, so an empty input gives the same schema.

**Run form** has `chrom`, `start`, `end` and one column per aggregate or
statistic, with `zone_id` first under `with_zone_id()` and `bin` after
it under `with_bin()`. Several `resample` value columns give one struct
column per value column, with one field per statistic. Rows are in zone
order, then bin order, so a `-` zone's bins come in reverse genomic order,
and a `bins=n` result reshapes to a matrix of one row per zone:
`t["mean"].to_numpy().reshape(-1, n)`.

**Zone form** has one dense row per zone, with `chrom`, `start`, `end` and
one list column per aggregate or statistic, plus:

| Grid | Extra columns | List type |
| --- | --- | --- |
| `bins=n`, `coords=False` | none | `FixedSizeList(n)` |
| `bin_size=w`, `coords=False` | `bin_size`, always `w` | `LargeList` |
| edges or disjoin, `coords=False` | none | `LargeList` |
| any grid, `coords=True` | `starts` and `ends`; no `bin_size` | as above |
| an oriented grid | also `reversed` | as above |

`zone_id` comes first under `with_zone_id()`. On a `-` zone every list is
reversed, `starts` and `ends` included, and `reversed` is true.

A result has no table metadata. A run-form `value` column keeps its input
field's metadata, except a suggested fill.

### The functions

- A parameter that takes a list of names (`aggregates`, `statistics`,
  `signal`) also takes a single string, which means a list of that one
  name.
- `grid=` takes a `Grid`; anything else is a `TypeError`.
- `resample_summaries` takes `exact=False` by default, which weights a
  summary record that crosses a bin by its overlap. `exact=True` raises
  `ValueError` for such a record instead.
- `ox.slice(data, zones, *, signal=(), orient=None)` is `resample` with
  the statistic `value` over `ox.grid(zones, bin_size=1,
  orient=orient).as_zones()`. Its output has `chrom`, `start`, `end`,
  `reversed` when `orient` is given, and the values, with one element per
  base. `signal` must name at least one column.
- `data` is an oxbow reader or anything that exports Arrow: a table, a
  record batch, a `pa.RecordBatchReader`, a Polars frame or a mapping of
  columns. A reader with an index is read only over the regions that the
  grid's bins read, intersected with its declared regions, and only the
  columns that the call needs are decoded. The zones are computed in groups
  of up to 4096 consecutive zones, and each group's regions are read once.
  Any other input is read once.
- `resample` and `slice` also take a strand dict `{"+": a, "-": b}` on an
  oriented grid: `a` is read for the `+` zones and `b` for the `-` zones.
  Every zone must be on `+` or `-`, and the two inputs must give the same
  value columns. `rasterize` and `resample_summaries` refuse a strand dict
  with `TypeError`.
- A call returns a `pa.Table`. With `stream=True`, it returns a
  `pa.RecordBatchReader` of the same rows, in zone order, with one batch
  per group of zones as soon as the group is computed. An error after some
  groups gives no table; a stream raises it when the stream is read.
- A call warns once when input rows had no place in the output: rows on a
  contig outside the grid's contig list (see "Contigs" for when these are
  counted), rows cut to their contig, and rows with a null `chrom`, `start`
  or `end`. When a reader was read in several groups, a row in two groups'
  regions is counted twice, so the warning says "at least". It also warns
  when no row of an in-memory input lies on a contig of the grid's zones.
- `ox.merge(bins, *, drop_gaps=False, stream=False)` joins the adjacent
  equal bins of a run-form result into runs. Two bins join when they touch,
  lie on one contig, have the same `zone_id` when the result has one, and
  have equal statistics; a null equals a null and a NaN equals a NaN. With
  `drop_gaps=True`, the gaps are dropped first: a gap is a bin whose
  statistics are all 0 or null. A covered bin whose statistics are all 0,
  such as a `sum`-only bin with a sum of 0, is also a gap; asking for
  `count` or `bases_covered` as well keeps it. The output has the input's
  columns except `bin`. A zone-form
  input is a `ValueError`. Without `drop_gaps` the runs cover every bin, as
  bedtools `genomecov -bga` does; with it, only the covered runs, as `-bg`
  does. `ox.union` stays the builder of regions to read.
- `FastaFile.slices(zones, *, orient=None, zones_per_batch=None)` gives the
  bases of a FASTA file for each zone, with `chrom`, `start`, `end`,
  `reversed` when `orient` is given, and `sequence`, as `ox.slice` gives a
  signal's. A sequence slice is not a kernel operation, so it stays a
  method of the FASTA reader. `BigWigFile.slices` is gone: `ox.slice(bw,
  zones, signal="value")` reads the file over the zones.

Reader selections reject a bare string (section 2) and kernel name lists
accept one. The difference is deliberate. A reader selection gives `"*"` a
meaning of its own and takes typed entries, so a string there is ambiguous.
A kernel name list holds names only.

### Reference: the expression language

This reference records what the code does, and changes no rule above.
`filter`, `with_column` and the `weight` argument of `events` take an
expression over the input's columns. The section "Expressions" of the
`oxbow.kernel` module docstring describes the language: names, literals,
operators and their precedence, numbers, strings, nulls, how `filter` and
the values read a result, the column types, and the errors. It is installed
with the package, so `help(oxbow.kernel)` shows it. The tests in
`python/oxbow/tests/test_expressions.py` check each rule, and run the examples in
the docstrings.

## 7. Errors

**Decided.**

| Situation | Exception | Raised |
|---|---|---|
| An argument of the wrong kind, such as `None` or a bare string as a selection | `TypeError` | at the call |
| A bad value: an unknown column, contig, sample or key, or a bad coordinate | `ValueError` | at the call where the file can tell, otherwise during the read |
| A feature the format does not have, such as regions in a FASTQ file | `ValueError` | at the call |
| A feature not built yet, such as partitions of a CRAM file | `NotImplementedError` | at the call |
| An index out of range, in `partition(i)` or `zoom(k)` | `IndexError` | at the call |
| An I/O failure in the byte source | `OSError` | wherever it happens, including during a scan |
| A byte source that breaks the `read_ranges` contract: a wrong number of buffers, an answer that is not a buffer of bytes, or a buffer of the wrong length | `ValueError` | wherever it happens, including during a scan |
| Corrupt data | `ValueError` (`pyarrow.ArrowInvalid` is a subclass) | during the read |
| `KeyboardInterrupt` | re-raised unchanged | |

An error message names the Python argument at fault. It does not show JSON
positions or the core's option names.

An exception raised while a scan runs, such as an `OSError` or a
`KeyboardInterrupt` from the byte source, keeps its type and message on
every path that oxbow provides: `read`, iterating `scan`, and the `to_*`
conversions. A caller may instead pass the reader that `scan` returns
through the Arrow C stream, as `pa.RecordBatchReader.from_stream` or a
library that reads `__arrow_c_stream__` does. The C stream carries only an
error code and a message, so on that path an `OSError` arrives as an I/O
error and any other exception, a `KeyboardInterrupt` included, arrives as
`pyarrow.ArrowInvalid` with the same message.
