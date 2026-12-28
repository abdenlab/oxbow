"""A BAM on S3 through fsspec's HTTP filesystem: one round trip per scan
step. Runs when OXBOW_NETWORK is set."""

import os

import pytest

import oxbow as ox
from oxbow import io as oxio

URL = "https://s3.amazonaws.com/1000genomes/phase3/data/HG00096/alignment/HG00096.mapped.ILLUMINA.bwa.GBR.low_coverage.20120522.bam"

pytestmark = pytest.mark.skipif(
    not os.environ.get("OXBOW_NETWORK"),
    reason="set OXBOW_NETWORK=1 to run against the S3 BAM",
)


class Counting(oxio.FsspecFile):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.calls = 0
        self.ranges = 0

    def read_ranges(self, ranges):
        self.calls += 1
        self.ranges += len(ranges)
        return super().read_ranges(ranges)


def test_http_bam_window():
    fsspec = pytest.importorskip("fsspec")
    pytest.importorskip("aiohttp")
    fs = fsspec.filesystem("https")
    src = Counting(fs, URL)
    bam = ox.BamFile(src)
    assert bam.contigs[0] == ("1", 249_250_621)
    opened = src.calls
    t = bam.with_regions(("20", 1_000_000, 1_020_000)).read()
    assert t.num_rows > 100
    steps = src.calls - opened
    assert steps <= 10, f"{steps} round trips for one window"
    assert t.column("chrom").to_pylist()[0] == "20"


UCSC = "https://genome.ucsc.edu/goldenPath/help/examples/"


@pytest.mark.parametrize(
    "name, columns",
    [
        (
            "bigNarrowPeak.bb",
            {"signalValue": "float", "pValue": "float", "peak": "int32"},
        ),
        (
            "bigGenePred.bb",
            {"exonFrames": "list<item: int32 not null>", "geneName": "string"},
        ),
    ],
)
def test_ucsc_bigbed_autosql(name, columns):
    """UCSC's example bigBeds over HTTP: the attributes past the standard
    columns typed from each file's autoSql."""
    fsspec = pytest.importorskip("fsspec")
    pytest.importorskip("aiohttp")
    bb = ox.BigBedFile(oxio.FsspecFile(fsspec.filesystem("https"), UCSC + name))
    for col, ty in columns.items():
        assert str(bb.schema.field(col).type) == ty, col
    chrom = bb.contigs[0][0]
    t = bb.with_regions((chrom, 0, 2_000_000)).read()
    assert t.num_rows > 0 and t.column("rest").to_pylist()[0] == ""
