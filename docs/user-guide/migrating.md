# Migrating from 0.8

Version 0.9 has a new engine and a new Python API. There is one class per format:

| 0.8 | 0.9 |
| --- | --- |
| `ox.from_bam`, `from_sam`, `from_cram` | `ox.BamFile`, `SamFile`, `CramFile` |
| `ox.from_vcf`, `from_bcf` | `ox.VcfFile`, `BcfFile` |
| `ox.from_gff`, `from_gtf` | `ox.GffFile`, `GtfFile` |
| `ox.from_bed` | `ox.BedFile` |
| `ox.from_bigwig`, `from_bigbed` | `ox.BigWigFile`, `BigBedFile` |
| `ox.from_fasta`, `from_fastq` | `ox.FastaFile`, `FastqFile` |

The functions of 0.8 still work and give the same results as before. Each one warns, and all of them will be removed in 1.0. Python 3.11 or later is required.

## Reading

```python
import oxbow as ox

# 0.8
ox.from_bam("sample.bam").regions("chr1:10001-20000").pl()

# 0.9
ox.BamFile("sample.bam").with_regions("chr1:10,001-20,000").to_polars()
```

- `regions(...)` is now `with_regions(...)`. It also takes a `(chrom, start, end)` tuple, which is 0-based and half-open.
- `read()` gives a `pyarrow.Table`, and `scan()` gives a stream of batches.
- `to_polars()`, `to_pandas()`, `to_dask()` and `to_duckdb()` remain. The short forms `pl()`, `pd()` and `dd()` are gone.
- `to_duckdb()` takes an optional connection, and an optional `name=` for use in SQL.
- `zoom(...)` takes the position of a level in `zoom_levels`, not its resolution: `zoom(0)` is the finest. A resolution is an error, unless the file has that many levels.
- A gzipped or indexed file is recognized. There is no `compression` argument.

## Region strings

**A region string is now 1-based and closed for every format**, as in samtools. In 0.8, it followed the file's `coords`, so for BED, bigWig and bigBed it was 0-based and half-open. The same string can now give one more base at the start, without a warning.

To keep what a string meant for those formats, write a tuple:

```python
# 0.8
ox.from_bigwig("signal.bw").regions("chr1:100-200")

# 0.9
ox.BigWigFile("signal.bw").with_regions(("chr1", 100, 200))
```

- The bracket forms, such as `"chr1:[100,200)"`, are gone. Use a tuple.
- Commas can separate thousands, and underscores cannot.
- Several regions are read as one: each record comes back once, in file order. In 0.8, a record that overlapped two regions came back twice.

## Columns

**Positions are 0-based and half-open in every format.** In 0.8, SAM, BAM, CRAM, VCF, BCF, GFF and GTF starts were 1-based by default, so their starts are now one less. Pass `coords="11"` to keep 1-based starts. BED, bigWig and bigBed do not change.

Some columns have new names, the same in every format:

| Format | 0.8 | 0.9 |
| --- | --- | --- |
| SAM, BAM, CRAM | `qname`, `rname`, `pos`, `end` | `name`, `chrom`, `start`, `end` |
| | `seq`, `qual` | `sequence`, `quality_scores` (a list of numbers) |
| | `flag`, `mapq` | `flags`, `mapping_quality` |
| | `cigar` (text) | `cigar` (a list of `op` and `len`) |
| | `rnext`, `pnext`, `tlen` | `mate_chrom`, `mate_start`, `template_length` |
| VCF, BCF | `pos` | `start`, `end` |
| GFF, GTF | `seqid`, `frame` | `chrom`, `phase` |
| FASTQ | `quality` | `quality_scores` (a list of numbers) |

SAM, BAM and CRAM also have a `strand` column, and a mapping quality of 255 ("not available") is null.

## INFO fields, samples, tags and attributes

These are read only when you ask for them. In 0.8, a VCF's `info` column was there by default.

```python
ox.VcfFile("calls.vcf.gz", info_fields=["AC", "AF"])
ox.VcfFile("calls.vcf.gz").with_samples("*")
ox.BamFile("sample.bam", tags=[("NM", "i"), ("MD", "Z")])
```

## Rust

The `oxbow` crate has a new API too. It plans which bytes to read, and your code fetches them. The 0.8 crate stays on crates.io.
