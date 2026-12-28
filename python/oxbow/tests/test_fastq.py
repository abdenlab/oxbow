"""FastqFile against pysam's FastxFile, plain and gzip, in small windows."""

import pyarrow as pa
import pysam
import pytest

import oxbow as ox
from oxbow import io as oxio


@pytest.fixture(scope="module")
def expected(fixtures):
    with pysam.FastxFile(str(fixtures / "sample.fastq")) as f:
        return [
            (r.name, r.comment or None, r.sequence, list(r.get_quality_array()))
            for r in f
        ]


def rows(t):
    return [
        (r["name"], r["description"], r["sequence"], r["quality_scores"])
        for r in t.to_pylist()
    ]


def test_plain_matches_pysam(fixtures, expected):
    fq = ox.FastqFile(fixtures / "sample.fastq")
    assert fq.columns == ["name", "description", "sequence", "quality_scores"]
    assert fq.contigs == []
    t = fq.read()
    assert t.num_rows == len(expected) == 37
    assert rows(t) == expected
    assert t.schema.field("quality_scores").nullable is False


def test_gzip_members_across_small_windows(fixtures, expected):
    # the gzip fixture has seven members; a 777-byte window splits members,
    # records and lines across steps
    for path in ["sample.fastq", "sample.fastq.gz"]:
        src = oxio.LocalFile(fixtures / path, window=777)
        assert rows(ox.FastqFile(src).read()) == expected
        assert rows(ox.FastqFile(src, batch_size=5).read()) == expected
    data = (fixtures / "sample.fastq.gz").read_bytes()
    assert rows(ox.FastqFile(data).read()) == expected
    # a source that cannot tell its size ends at the first short read
    assert (
        rows(
            ox.FastqFile(oxio.RangeFunction(lambda s, e: data[s:e], window=1000)).read()
        )
        == expected
    )


def test_streaming_and_projection(fixtures, expected):
    fq = ox.FastqFile(fixtures / "sample.fastq", quality_scores=False)
    batches = list(fq.scan(columns=["sequence", "name"], batch_size=10))
    assert [b.num_rows for b in batches] == [10, 10, 10, 7]
    assert [
        (r["sequence"], r["name"]) for r in pa.Table.from_batches(batches).to_pylist()
    ] == [(e[2], e[0]) for e in expected]
    # Refused when declared, before anything is read.
    with pytest.raises(ValueError, match="no positions"):
        fq.with_regions(("chr1", 0, 10))


def test_bad_quality_offset(fixtures):
    # Corrupt data is a ValueError (contract section 7), which ArrowInvalid
    # subclasses but need not be.
    with pytest.raises(ValueError):
        ox.FastqFile(fixtures / "sample.fastq", quality_offset=64).read()
