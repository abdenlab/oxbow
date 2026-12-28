"""SamFile against BamFile on the same records, plain and indexed."""

import warnings

import pysam
import pytest
from _arrow import pylist

import oxbow as ox
from oxbow import io as oxio

REGION = ("chr1", 10_000, 11_000)


@pytest.fixture(scope="module")
def sam_paths(fixtures, tmp_path_factory):
    d = tmp_path_factory.mktemp("sam")
    plain = d / "sample.sam"
    with (
        pysam.AlignmentFile(str(fixtures / "sample.bam")) as src,
        pysam.AlignmentFile(str(plain), "w", header=src.header) as out,
    ):
        for r in src.fetch(until_eof=True):
            out.write(r)
    gz = d / "indexed.sam"
    gz.write_bytes(plain.read_bytes())
    pysam.tabix_index(str(gz), preset="sam", force=True)
    return plain, d / "indexed.sam.gz"


def test_plain_matches_bam(fixtures, sam_paths):
    plain, _ = sam_paths
    bam = ox.BamFile(fixtures / "sample.bam")
    sam = ox.SamFile(oxio.LocalFile(plain, window=4000), batch_size=50)
    assert not sam.has_index
    assert not isinstance(sam, ox.BamFile) and sam.unplaced is None
    assert sam.columns == bam.columns
    assert sam.contigs == bam.contigs
    assert sam.metadata()["header"]["SQ"] == bam.metadata()["header"]["SQ"]
    assert sam.read().to_pylist() == bam.read().to_pylist()
    with pytest.warns(UserWarning, match="no index"):
        declared = sam.with_regions(REGION)
    assert declared.read().to_pylist() == bam.with_regions(REGION).read().to_pylist()


def test_indexed_regions_match_bam(fixtures, sam_paths):
    _, gz = sam_paths
    bam = ox.BamFile(fixtures / "sample.bam", tags=[("NM", "i")])
    sam = ox.SamFile(gz, tags=[("NM", "i")])
    assert sam.has_index
    # The tabix index counts the unplaced reads, as the BAI does.
    assert sam.unplaced == bam.unplaced is not None
    assert ox.SamFile(gz, index=False).unplaced is None
    assert (
        sam.with_regions(REGION).read().to_pylist()
        == bam.with_regions(REGION).read().to_pylist()
    )
    assert (
        sam.with_regions("chr1").read().to_pylist()
        == bam.with_regions("chr1").read().to_pylist()
    )
    assert sam.read().to_pylist() == bam.read().to_pylist()
    assert sam.with_tags([]).columns == bam.with_tags([]).columns


def test_tag_matching(tmp_path):
    """An integer under an `f` declaration is converted when
    Float32 holds it exactly; a repeated tag is an error, as recommended."""
    head = "@SQ\tSN:c1\tLN:100\n"
    rec = "r{}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t{}\n"
    path = tmp_path / "tags.sam"
    path.write_text(head + rec.format(1, "rq:i:3") + rec.format(2, "rq:f:0.5"))
    t = ox.SamFile(path, tags=[("rq", "f")]).read()
    assert t.column("tags").to_pylist() == [{"rq": 3.0}, {"rq": 0.5}]
    path.write_text(head + rec.format(1, "rq:i:16777217"))
    with pytest.raises(ValueError):
        ox.SamFile(path, tags=[("rq", "f")]).read()
    path.write_text(head + rec.format(1, "XS:i:1\tXS:i:2"))
    with pytest.raises(ValueError):
        ox.SamFile(path).with_tags(False, undeclared=True).read()


def test_tag_catch_all_selections(tmp_path):
    """A tag whose type varies between tools (XS:i from Bowtie2, XS:A from
    HISAT2) reads through the catch-all, which keeps the source text."""
    head = "@SQ\tSN:c1\tLN:100\n"
    rec = "r{}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t{}\n"
    path = tmp_path / "xs.sam"
    path.write_text(
        head
        + rec.format(1, "XS:i:5\tNM:i:0\tMM:Z:C+m,0;")
        + rec.format(2, "XS:A:+\tNM:i:1")
    )
    other = lambda sel: [
        dict(r)
        for r in pylist(
            ox.SamFile(path)
            .with_tags(False, undeclared=sel)
            .read()
            .column("tags_other")
        )
    ]
    assert other(["XS"]) == [{"XS": "i:5"}, {"XS": "A:+"}]
    assert other({"exclude": ["MM"]}) == [
        {"XS": "i:5", "NM": "i:0"},
        {"XS": "A:+", "NM": "i:1"},
    ]
    assert other(True) == other("*")


def test_a_contig_that_sq_leaves_out(tmp_path):
    """A record whose RNAME or RNEXT is not in @SQ is read, without a
    warning, and its contig is added to the dictionary. A region on it scans
    the file without an index, and reads through an index with one."""
    head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\n"
    rec = "{}\t{}\t{}\t{}\t60\t4M\t{}\t{}\t0\tACGT\tIIII\n"
    body = (
        rec.format("r1", 1, "c1", 5, "cX", 7)
        + rec.format("r2", 0, "c1", 9, "*", 0)
        + rec.format("r3", 1, "cX", 3, "=", 20)
        + rec.format("r4", 0, "cX", 20, "c1", 5)
    )
    plain = tmp_path / "unlisted.sam"
    plain.write_text(head + body)
    sam = ox.SamFile(plain)
    assert not sam.has_index and sam.contigs == [("c1", 100)]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t = sam.read()
    assert t.column("name").to_pylist() == ["r1", "r2", "r3", "r4"]
    assert t.column("chrom").to_pylist() == ["c1", "c1", "cX", "cX"]
    assert t.column("start").to_pylist() == [4, 8, 2, 19]
    assert t.column("mate_chrom").to_pylist() == ["cX", None, "cX", "c1"]
    with pytest.warns(UserWarning, match="no index"):
        declared = sam.with_regions("cX")
    assert declared.read().column("name").to_pylist() == ["r3", "r4"]
    with pytest.warns(UserWarning, match="no index"):
        declared = sam.with_regions(("cX", 10, 30))
    assert declared.read().column("name").to_pylist() == ["r4"]

    gz = tmp_path / "unlisted-indexed.sam"
    gz.write_text(head + body)
    pysam.tabix_index(str(gz), preset="sam", force=True)
    indexed = ox.SamFile(tmp_path / "unlisted-indexed.sam.gz")
    assert indexed.has_index
    assert indexed.contigs == [("c1", 100), ("cX", None)]
    assert indexed.read().to_pylist() == t.to_pylist()
    got = indexed.with_regions("cX").read()
    assert got.column("name").to_pylist() == ["r3", "r4"]
    with pytest.raises(ValueError, match="unknown contig"):
        indexed.with_regions("cY")
