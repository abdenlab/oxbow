"""Opening through the core's open protocol: what the file classes find
beside a file, and what they say when a file cannot be read."""

import gzip
import shutil

import pytest
from _arrow import assert_same_rows

import oxbow as ox


def _index_status(f):
    """The status of the index companion, which the API does not expose:
    these tests check the Python lookup of companions."""
    return f._facts()["companions"]["index"]


def test_index_discovery(fixtures, tmp_path):
    bam = ox.BamFile(fixtures / "sample.bam")
    assert not hasattr(bam, "info")
    assert bam._facts()["format"] == "bam"
    assert bam.has_index and _index_status(bam) == "found"
    # x.bam's index is also looked for as x.bai.
    shutil.copy(fixtures / "sample.bam", tmp_path / "x.bam")
    absent = ox.BamFile(tmp_path / "x.bam")
    assert not absent.has_index and _index_status(absent) == "absent"
    shutil.copy(fixtures / "sample.bam.bai", tmp_path / "x.bai")
    found = ox.BamFile(tmp_path / "x.bam")
    assert found.has_index and _index_status(found) == "found"
    assert found._index.describe().endswith("x.bai")
    # False turns the index off.
    off = ox.BamFile(fixtures / "sample.bam", index=False)
    assert not off.has_index and _index_status(off) == "not looked for"
    # A string is always a path, so "none" names a file, and its absence says
    # how to turn the index off.
    with pytest.raises(FileNotFoundError, match="pass False"):
        ox.BamFile(fixtures / "sample.bam", index="none")
    # Bytes give no names to derive from.
    data = ox.BamFile(ox.io.Bytes((fixtures / "sample.bam").read_bytes()))
    assert not data.has_index and _index_status(data) == "not looked for"


def test_plain_gzip_vcf_and_sam_are_read_whole(fixtures, tmp_path):
    for cls, name in [(ox.VcfFile, "sample.vcf.gz"), (ox.SamFile, "sample.sam.gz")]:
        path = tmp_path / name
        path.write_bytes(gzip.compress(gzip.decompress((fixtures / name).read_bytes())))
        f = cls(path)
        assert not f.has_index
        assert _index_status(f) == "not used: the file is not BGZF"
        assert_same_rows(f.read(), cls(fixtures / name).read())
        # As for BED, an index found beside it is an error.
        shutil.copy(fixtures / f"{name}.tbi", tmp_path / f"{name}.tbi")
        with pytest.raises(ValueError, match="recompress it with bgzip"):
            cls(path)


def test_uncompressed_bam_and_bcf(fixtures, tmp_path):
    import pysam

    # htslib's uncompressed output ("wbu", samtools -u) is BGZF at level 0.
    with (
        pysam.AlignmentFile(fixtures / "sample.bam") as src,
        pysam.AlignmentFile(tmp_path / "u.bam", "wbu", header=src.header) as dst,
    ):
        for rec in src.fetch(until_eof=True):
            dst.write(rec)
    assert_same_rows(
        ox.BamFile(tmp_path / "u.bam").read(),
        ox.BamFile(fixtures / "sample.bam").read(),
    )
    # A raw stream with no BGZF framing is read whole.
    for cls, name in [(ox.BamFile, "sample.bam"), (ox.BcfFile, "sample.bcf")]:
        raw = tmp_path / f"raw-{name}"
        raw.write_bytes(gzip.decompress((fixtures / name).read_bytes()))
        f = cls(raw)
        assert not f.has_index
        assert _index_status(f) == "not used: the file is not BGZF"
        assert_same_rows(f.read(), cls(fixtures / name).read())


def test_a_named_index_that_is_missing_is_an_error(fixtures):
    with pytest.raises(FileNotFoundError):
        ox.BamFile(fixtures / "sample.bam", index=fixtures / "no-such.bai")
