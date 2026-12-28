---
jupytext:
  text_representation:
    format_name: myst
kernelspec:
  display_name: Python 3
  name: python3
---

# Quickstart

Oxbow reads genomic files as tables. You open a file, say what you want from it, and read it into the data frame library you use.

:::{note}
This page describes version 0.9. If you are coming from 0.8, see [Migrating from 0.8](../user-guide/migrating.md).
:::

## Open a file

There is one class for each file format.

```{code-cell} ipython3
import oxbow as ox

bam = ox.BamFile("data/sample.bam")
bam.columns
```

This reads only the header, and the index if there is one next to the file. The records are read when you ask for them.

| Data | Classes |
| --- | --- |
| Alignments | `BamFile`, `SamFile`, `CramFile` |
| Variants | `VcfFile`, `BcfFile` |
| Intervals | `BedFile`, `BigBedFile`, `IntervalFile` |
| Annotations | `GffFile`, `GtfFile` |
| Signal | `BigWigFile` |
| Sequences | `FastaFile`, `FastqFile` |

## Get a data frame

```{code-cell} ipython3
bam.to_polars()
```

`to_pandas()` gives a pandas data frame, and `read()` gives a [PyArrow](https://arrow.apache.org/docs/python/) table.

If you need only some columns, name them. The others are not parsed, which is faster.

```{code-cell} ipython3
bam.to_polars(columns=["chrom", "start", "end", "mapping_quality"], limit=3)
```

Every format calls its position columns `chrom`, `start` and `end`. Positions are 0-based and half-open: the first 100 bases of a chromosome are `start=0`, `end=100`.

## Read regions

`with_regions` limits a read to the records that overlap a region.

```{code-cell} ipython3
bam.with_regions("chr1:900,001-1,100,000").to_polars()
```

You can write a region in two ways:

- A string, such as `"chr1:101-200"`, counts from 1 and includes both ends, as in a genome browser or samtools.
- A tuple, such as `("chr1", 100, 200)`, is 0-based and half-open, like the columns.

Those two are the same 100 bases. `"chr1"` alone is the whole chromosome.

To read many regions at once, pass a list, or a data frame with the columns `chrom`, `start` and `end`.

```{code-cell} ipython3
import polars as pl

peaks = pl.DataFrame({
    "chrom": ["chr1", "chr3"],
    "start": [10_000, 190_000],
    "end": [20_000, 200_000],
})
bam.with_regions(peaks).to_polars(columns=["chrom", "start", "end"])
```

Each record comes back once, in file order, even if it overlaps several of the regions.

`with_regions` returns a new object and leaves `bam` as it was. All the `with_` methods work this way, so you can keep one open file and make many reads from it.

:::{tip}
Region reads are fast when the file has an index (`.bai`, `.csi`, `.tbi`, `.crai`). BigWig and bigBed files have one built in. Without an index, oxbow reads the whole file and warns you. CRAM files need an index.
:::

## Query lazily

With `lazy=True`, Polars reads only what the query needs. Here that is three columns of one chromosome.

```{code-cell} ipython3
(
    bam.to_polars(lazy=True)
    .filter(pl.col("chrom") == "chr1", pl.col("mapping_quality") > 30)
    .select("chrom", "start", "end")
    .collect()
)
```

To use SQL, open the file in [DuckDB](https://duckdb.org/) under a name.

```{code-cell} ipython3
import duckdb

bam.with_regions(["chr1", "chr3"]).to_duckdb(name="reads")
duckdb.sql("SELECT chrom, count(*) AS n FROM reads GROUP BY chrom ORDER BY chrom")
```

DuckDB also reads only the columns it needs, but it looks at every record. Use `with_regions` to limit those.

## Read tags, INFO fields, samples and attributes

Some formats let each file define its own fields. Oxbow leaves these out until you ask for them.

### SAM, BAM and CRAM tags

```{code-cell} ipython3
bam.with_tags([("NM", "i"), ("MD", "Z")]).to_polars(columns=["name", "tags"], limit=3).unnest("tags")
```

The codes are the ones in the SAM format: `i` is an integer and `Z` is text. With no arguments, `with_tags()` looks at the first 1,024 records and takes every tag that it finds.

### VCF and BCF INFO fields

The header lists these fields and their types, so names are enough.

```{code-cell} ipython3
vcf = ox.VcfFile("data/sample.vcf.gz")
vcf.with_info_fields(["TYPE", "DP"]).to_polars(columns=["chrom", "start", "info"], limit=3).unnest("info")
```

`with_info_fields()` takes them all.

### VCF and BCF samples

```{code-cell} ipython3
calls = vcf.with_samples(["NA12891", "NA12892"], genotype_fields=["GT", "DP"])
df = calls.to_polars(columns=["chrom", "start", "genotypes"], limit=2)
df
```

Each row holds a list of samples and a matching list for each genotype field. To get one row per sample:

```{code-cell} ipython3
df.unnest("genotypes").explode("sample_id", "GT", "DP")
```

`with_samples()` takes every sample and field. `vcf.header_samples` lists the samples.

### GFF and GTF attributes

```{code-cell} ipython3
gtf = ox.GtfFile("data/sample.sorted.gtf.gz")
(
    gtf.with_attributes(["gene_name", "gene_type"])
    .to_polars(columns=["chrom", "start", "end", "type", "attributes"], limit=3)
    .unnest("attributes")
)
```

As with tags, `with_attributes()` finds the names from the first 1,024 records.

## Read BED files

A BED file does not say what its columns are. By default, you get the first three and the rest as text. Use `bed_schema` to say how many standard columns there are.

```{code-cell} ipython3
ox.BedFile("data/sample.bed.gz", bed_schema="bed9").to_polars(limit=3)
```

Names such as `"narrowPeak"` and `"bedGraph"` work too. For other columns, give `fields` with names and types, in order:

```{code-cell} ipython3
bed = ox.BedFile(
    "data/sample.bed.gz",
    bed_schema="bed3+",
    fields=[("compartment", "string")],
)
bed.to_polars(limit=3)
```

A bigBed file often describes its own columns. `BigBedFile` uses that description when it is there.

## Read signal and sequence

A bigWig file is a table of intervals, each with a value.

```{code-cell} ipython3
bw = ox.BigWigFile("data/sample.bw")
bw.with_regions("chr21:33,000,001-34,000,000").to_polars()
```

It also holds summaries at lower resolutions, called zoom levels. `zoom_levels` gives the size of each one in bases, and `zoom(i)` reads the level at that position in the list.

```{code-cell} ipython3
bw.zoom_levels
```

```{code-cell} ipython3
bw.zoom(1).to_polars()
```

For FASTA files, `sequence` returns the bases of one region as a string.

```{code-cell} ipython3
fa = ox.FastaFile("data/sample-ref.fa")
fa.sequence("chr1:1-10"), fa.sequence("chr1:1-10", strand="-")
```

## Summarize over bins

Oxbow can also count records, or average a signal, over bins of the genome. First make a grid of bins, then choose what to compute.

`rasterize` counts the records that overlap each bin:

```{code-cell} ipython3
grid = ox.grid(contigs=bam.contigs, bin_size=1_000_000)
counts = ox.rasterize(bam, grid=grid, aggregates="count")
pl.from_arrow(counts).filter(pl.col("count") > 0)
```

`resample` summarizes a signal. Here, the grid cuts each of two windows into 4 bins:

```{code-cell} ipython3
windows = pl.DataFrame({
    "chrom": ["chr21", "chr21"],
    "start": [10_390_000, 33_390_000],
    "end": [10_400_000, 33_400_000],
})
grid = ox.grid(windows, bins=4)
means = ox.resample(bw, grid=grid, signal="value", statistics="mean")
pl.from_arrow(means)
```

A bin with no data is null. Use `grid.as_zones()` to get one row per window instead, with its 4 values in a list.

These functions return PyArrow tables. They also accept data frames, as long as the columns are `chrom`, `start` and `end`.

## Read remote files

A URL works like a path. Only the parts of the file that you need are downloaded.

```python
url = "https://oxbow-ngs.s3.us-east-2.amazonaws.com/example.bam"
ox.BamFile(url).with_regions("chr1:82,744-85,000").to_polars()
```

URLs such as `s3://` and `gs://` go through [fsspec](https://filesystem-spec.readthedocs.io/), and need its package for that service, such as `s3fs`. To set credentials or other options, pass the filesystem and the path:

```python
import s3fs

fs = s3fs.S3FileSystem(anon=True)
ox.BamFile((fs, "oxbow-ngs/example.bam"))
```

If the index is somewhere else, pass it as the second argument.

## Read files larger than memory

`scan()` gives the records in batches, so only one batch is in memory at a time.

```{code-cell} ipython3
for batch in bam.scan(batch_size=4):
    print(batch.num_rows)
```

To read in parallel, split the file with `with_partitions`. [Dask](https://www.dask.org/) gets one partition for each part:

```python
ddf = bam.with_partitions(16).to_dask()
```

Splitting needs an index, and 16 is the most you will get: a small file is split into fewer parts. CRAM files cannot be split yet.
