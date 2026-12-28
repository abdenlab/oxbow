"""Regions on files without an index, and contigs that a file does not list
(contract section 5, "Contigs that the file does not list").

Without an index, a text format's contig list is not complete. A region is
then read by scanning the whole file and keeping the records on it, with a
warning, and a contig that the list leaves out is not an error. With an
index, or in a format that stores contigs as IDs, the list is complete, and
a region on a contig that it leaves out raises when the region is declared.

The Polars column of the contract's table (a pushed-down filter on a contig
that the file does not list) is covered by ``test_pushdown.py``: its
``absent`` predicate on every format, and its ``chrom`` predicate on the VCF
copy without an index, whose header leaves out contig "1".
"""

import gzip
import warnings

import pyarrow as pa
import pyarrow.compute as pc
import pytest
from _catalog import CASES, copy_without_index

import oxbow as ox

TEXT = {c.id: c for c in CASES if c.id in ("bed", "gff", "gtf", "interval", "vcf")}


def without_index(fixtures, tmp_path, case, setup):
    """The case's file without an index: decompressed (``"plain"``), or a
    BGZF copy without its companions (``"bgzf"``)."""
    if setup == "bgzf":
        return copy_without_index(fixtures, tmp_path, case)
    src = fixtures / case.path
    dest = tmp_path / "plain" / src.name.removesuffix(".gz")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(gzip.decompress(src.read_bytes()))
    return dest


def declare(reader, regions):
    """``reader.with_regions(regions)``, which must warn of the missing
    index."""
    with pytest.warns(UserWarning, match="no index"):
        return reader.with_regions(regions)


@pytest.mark.parametrize("setup", ["plain", "bgzf"])
@pytest.mark.parametrize("case", TEXT.values(), ids=TEXT.keys())
def test_a_region_without_an_index_scans_the_file(fixtures, tmp_path, case, setup):
    indexed = case.make(fixtures)
    bare = case.make(fixtures, source=without_index(fixtures, tmp_path, case, setup))
    assert not bare.has_index and not bare._core.contigs_complete()
    chrom = case.region[0]
    for region in (case.region, chrom):
        got = declare(bare, region).read()
        assert got.num_rows > 0
        assert got.to_pylist() == indexed.with_regions(region).read().to_pylist()
    # A contig that no record names reads no rows, and is not an error.
    assert declare(bare, "chrNone").read().num_rows == 0


@pytest.mark.parametrize("case", TEXT.values(), ids=TEXT.keys())
def test_an_unlisted_contig_with_an_index_raises_when_declared(fixtures, case):
    indexed = case.make(fixtures)
    assert indexed._core.contigs_complete()
    with pytest.raises(ValueError, match="unknown contig"):
        indexed.with_regions("chrNone")


def test_a_contig_the_header_lists_and_the_index_does_not_reads_nothing(fixtures):
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    assert "chr10" in dict(vcf.contigs)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert vcf.with_regions("chr10").read().num_rows == 0


@pytest.mark.parametrize(
    "make",
    [
        lambda fx: ox.BamFile(fx / "sample.bam"),
        lambda fx: ox.BcfFile(fx / "sample.bcf"),
        lambda fx: ox.VcfFile(fx / "sample.vcf.gz"),
        lambda fx: ox.BigWigFile(fx / "sample.bw"),
        lambda fx: ox.CramFile(
            fx / "cram" / "reads.cram", reference=fx / "cram" / "ref.fa"
        ),
    ],
    ids=["bam", "bcf", "vcf", "bigwig", "cram"],
)
def test_a_complete_list_refuses_an_unknown_contig_at_the_call(fixtures, make):
    reader = make(fixtures)
    with pytest.raises(ValueError, match="unknown contig"):
        reader.with_regions("chrZ")
    with pytest.raises(ValueError, match="unknown contig"):
        reader.with_regions(["chrZ"])


@pytest.mark.parametrize("case", [TEXT["bed"], TEXT["gff"]], ids=["bed", "gff"])
def test_the_row_check_reads_a_one_based_start(fixtures, tmp_path, case):
    path = without_index(fixtures, tmp_path, case, "plain")
    region = case.region
    zero = declare(case.make(fixtures, source=path), region).read()
    one = declare(case.make(fixtures, source=path, coords="11"), region).read()
    assert zero.num_rows > 0
    assert one.column("start").to_pylist() == [
        s + 1 for s in zero.column("start").to_pylist()
    ]
    assert one.drop_columns("start").equals(zero.drop_columns("start"))


@pytest.mark.parametrize("indexed", [True, False], ids=["indexed", "noindex"])
def test_a_list_is_read_as_a_union_in_file_order(fixtures, tmp_path, indexed):
    case = TEXT["bed"]
    if indexed:
        reader = case.make(fixtures)
    else:
        source = without_index(fixtures, tmp_path, case, "plain")
        reader = case.make(fixtures, source=source)
    # Out of file order, and two items that share the chr1 records.
    items = ["chr2", ("chr1", 0, None), "chr1:1-2,000,000"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        got = reader.with_regions(items).read()
        each = [reader.with_regions(e).read() for e in items]
        every = reader.read()
    assert [t.num_rows for t in each] == [3, 3, each[2].num_rows]
    assert each[2].num_rows > 0
    # Each record once, in the file's order.
    want = every.filter(pc.is_in(every["chrom"], pa.array(["chr1", "chr2"])))
    assert got.to_pylist() == want.to_pylist()
    assert got.column("chrom").to_pylist() == ["chr1"] * 3 + ["chr2"] * 3
