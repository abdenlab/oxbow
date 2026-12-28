# oxbow for Python

Region reads of genomic file formats into Arrow. One class per format; every scan is an Arrow stream.

```python
import oxbow as ox

bam = ox.BamFile("sample.bam")  # index found beside it
bam.with_regions(("chr1", 10_000, 11_000)).read()  # a pyarrow.Table
bam.with_regions("chr1:10,001-11,000").scan(batch_size=1024)  # a RecordBatchReader
vcf = ox.VcfFile("calls.vcf.gz", info_fields=True).with_samples("*")
bw = ox.BigWigFile("signal.bw")
bw.zoom(1).with_regions("chr21").read()
fa = ox.FastaFile("ref.fa")
fa.sequence("chr21:10,001-10,100", strand="-")  # a str, reverse complement

# Zones: a table of intervals, 0-based and half-open.
windows = {
    "chrom": ["chr21", "chr21"],
    "start": [10_000, 20_000],
    "end": [10_100, 20_100],
}
fa.slices(windows).read_all()  # one row per zone, the bases as a string
ox.slice(bw, windows, signal="value")  # per-base values, null where no data

members = ox.events(bam.with_regions("chr1").read(), position="span", stranded=False)
ox.rasterize(
    members,
    grid=ox.disjoin(members, contigs=bam.contigs),
    aggregates="count",
)  # depth, with a bin of count 0 for each gap

g = ox.grid(windows, bins=10)  # or bin_size=w, or ox.grid(contigs=..., bin_size=w)
means = ox.resample(bw, grid=g.as_zones(), signal="value", statistics="mean")
# one row per zone, 10 means; bw is read only over the windows
```

A slice of `fa` has the columns `chrom`, `start`, `end` and `sequence`, a
string with one character per base, `N` past the contig. A slice of `bw`
has the columns `chrom`, `start`, `end` and `value`, a list with one value
per base, null past the contig.

A grid, from `ox.grid` or `ox.disjoin`, gives the bins and the shape of
every result over it: run form (`as_runs()`, the default) has one row per
bin, and zone form (`as_zones()`) one row per zone with a list per
statistic. `with_zone_id()` and `with_bin()` add key columns.

Keyed columns (SAM tags, VCF INFO and genotypes, GFF attributes) are
opt-in: declare them in the constructor or with a `with_*` builder. See
`docs/python-api.md` in the source repository, and the docstrings
(`help(ox.BamFile)`).

Classes: `BamFile`, `SamFile`, `CramFile`, `VcfFile`, `BcfFile`, `BedFile`,
`GffFile`, `GtfFile`, `IntervalFile` (any delimited text of intervals),
`BigWigFile`, `BigBedFile` (and `BbiZoom` from `zoom(k)`), `FastaFile`,
`FastqFile`. Functions: `grid` and `disjoin`, which make a `Grid`;
`rasterize`, `resample` and `resample_summaries`, which take one as
`grid=`, and `ox.slice`; and `events`, `ox.filter`
and `with_column` to prepare their input. Source adapters are in `oxbow.io`.

Every class reads a whole file with `read()`, with or without an index. A
class whose records have positions (all but `FastaFile` and `FastqFile`)
also reads the regions declared with `with_regions(...)`. It reads them
through the index when there is one, and otherwise by reading the whole
file and keeping the records that overlap each region, with a warning.
`CramFile` reads regions only through its index.
`BamFile.with_regions(ox.unplaced())` reads the unplaced reads.

Development: `uv sync` in this directory builds the extension and the test
environment; `uv run pytest` runs the tests against pysam on the fixtures.
After a Rust change, `uv sync --reinstall-package oxbow`. The network test
runs with `OXBOW_NETWORK=1`.
