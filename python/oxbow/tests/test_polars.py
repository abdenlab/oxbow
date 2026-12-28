"""Files as Polars LazyFrames: the same rows as an eager filter, and the
filter's bounds on the locus read only the loci it can keep."""

import pytest

pl = pytest.importorskip("polars")

# After the skip, on purpose: the rest needs polars.
import oxbow as ox  # noqa: I001
from oxbow import io as oxio
from oxbow._polars import locus_predicate

import json


class Counting(oxio.LocalFile):
    """A local file that counts the bytes it hands out."""

    def __init__(self, path):
        super().__init__(path)
        self.read = 0

    def read_ranges(self, ranges):
        out = super().read_ranges(ranges)
        self.read += sum(len(b) for b in out)
        return out


@pytest.fixture
def bam(fixtures):
    return ox.BamFile(
        Counting(fixtures / "partition" / "multi.bam"),
        index=fixtures / "partition" / "multi.bam.bai",
    )


PREDICATES = [
    (pl.col("chrom") == "c1") & (pl.col("start") < 20_000) & (pl.col("end") > 10_000),
    ((pl.col("chrom") == "c1") & pl.col("start").is_between(5_000, 6_000))
    | ((pl.col("chrom") == "c3") & (pl.lit(1_000) > pl.col("end"))),
    pl.col("chrom").cast(pl.String) == "c2",
    pl.col("start") >= 395_000,
    pl.col("chrom").is_in(["c2", "c3"]),
    ~(pl.col("start") < 3),
    pl.col("mapping_quality") > 30,
]


@pytest.mark.parametrize("predicate", PREDICATES, ids=range(len(PREDICATES)))
def test_the_same_rows_as_an_eager_filter(bam, predicate):
    eager = pl.from_arrow(bam.read()).filter(predicate).select("name", "chrom", "start")
    lazy = (
        bam.to_polars(lazy=True)
        .filter(predicate)
        .select("name", "chrom", "start")
        .collect()
    )
    assert lazy.equals(eager)


def test_a_bounded_filter_reads_only_its_region(bam):
    bam.read()
    whole = bam.source.read
    bam.source.read = 0
    bam.with_regions("c2:1-2,000").read()
    region = bam.source.read
    bam.source.read = 0
    out = (
        bam.to_polars(lazy=True)
        .filter((pl.col("chrom") == "c2") & (pl.col("start") < 2_000))
        .collect()
    )
    assert out.height > 0
    assert bam.source.read == region < whole, (
        f"{bam.source.read} bytes, {region} for the region, {whole} for the file"
    )


def test_a_limit_before_a_filter_counts_the_first_rows(bam):
    p = pl.col("start") > 300_000
    lazy = bam.to_polars(lazy=True).head(2_000).filter(p).collect()
    assert lazy.equals(pl.from_arrow(bam.read()).head(2_000).filter(p))
    after = bam.to_polars(lazy=True).filter(p).head(10).collect()
    assert after.equals(pl.from_arrow(bam.read()).filter(p).head(10))


def test_a_limit_and_a_projection(bam):
    bam.read()
    whole = bam.source.read
    bam.source.read = 0
    head = bam.to_polars(lazy=True).select("name", "start").head(5).collect()
    assert head.columns == ["name", "start"] and head.height == 5
    assert head.equals(pl.from_arrow(bam.read(limit=5, columns=["name", "start"])))
    bam.source.read = 0
    bam.to_polars(lazy=True).head(5).collect()
    assert bam.source.read < whole / 2


def test_eager_takes_columns_and_limit(bam):
    got = bam.to_polars(columns=["start", "name"], limit=5)
    assert got.columns == ["start", "name"]
    assert got.equals(bam.to_polars().select("start", "name").head(5))
    assert bam.to_polars(limit=0).height == 0
    assert bam.to_polars(columns=[]).shape == (bam.read().num_rows, 0)
    with pytest.raises(ValueError, match="nope"):
        bam.to_polars(columns=["nope"])
    with pytest.raises(ValueError, match="twice"):
        bam.to_polars(columns=["name", "name"])
    with pytest.raises(ValueError, match="limit"):
        bam.to_polars(limit=-1)


def test_lazy_takes_no_columns_or_limit(bam):
    with pytest.raises(TypeError, match="select"):
        bam.to_polars(lazy=True, columns=["name"])
    with pytest.raises(TypeError, match="head"):
        bam.to_polars(lazy=True, limit=5)
    with pytest.raises(ValueError, match="batch_size"):
        bam.to_polars(lazy=True, batch_size=0)


def test_eager_and_other_formats(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    assert bam.to_polars().equals(pl.from_arrow(bam.read()))
    # Without an index, the region is read whole and filtered.
    plain = ox.BamFile(fixtures / "partition" / "multi.bam", index=False)
    f = (pl.col("chrom") == "c3") & (pl.col("start") < 500)
    assert (
        plain.to_polars(lazy=True)
        .filter(f)
        .collect()
        .equals(pl.from_arrow(plain.read()).filter(f))
    )
    # A bigWig cannot be read whole in one scan; each contig is read. The
    # same holds for a bigBed and a zoom level.
    for bbi in [
        ox.BigWigFile(fixtures / "sample.bw"),
        ox.BigBedFile(fixtures / "partition" / "multi.bb"),
        ox.BigWigFile(fixtures / "partition" / "multi.bw").zoom(1),
    ]:
        chrom = bbi.contigs[-1][0]
        f = (pl.col("chrom") == chrom) & (pl.col("start") >= 1_000)
        lazy = bbi.to_polars(lazy=True).filter(f).collect()
        assert lazy.height > 0, bbi
        assert lazy.equals(pl.from_arrow(bbi.read()).filter(f)), bbi
    # 1-based output: the filter is on the 1-based start.
    one = ox.BamFile(fixtures / "partition" / "multi.bam", coords="11")
    f = (pl.col("chrom") == "c1") & (pl.col("start") == 10_001)
    assert (
        one.to_polars(lazy=True)
        .filter(f)
        .collect()
        .equals(pl.from_arrow(one.read()).filter(f))
    )


def test_the_translation():
    def tr(e):
        return json.loads(locus_predicate(e))

    assert tr((pl.col("chrom") == "c1") & (pl.col("start") < 5)) == {
        "and": [{"chrom": ["c1"]}, {"start": ["lt", 5]}]
    }
    assert tr(pl.lit(10) > pl.col("end")) == {"end": ["lt", 10]}
    assert tr(pl.col("start").is_between(1, 9, closed="left")) == {
        "and": [{"start": ["ge", 1]}, {"start": ["lt", 9]}]
    }
    assert tr(pl.col("start") < 3.5) == "any"
    assert tr(pl.col("name") == "x") == "any"


class Recording(oxio.LocalFile):
    """A local file that records which threads read it, and can fail."""

    def __init__(self, path, fail_after=None):
        super().__init__(path)
        self.threads = set()
        self.calls = 0
        self.fail_after = fail_after

    def read_ranges(self, ranges):
        self.calls += 1
        if self.fail_after is not None and self.calls > self.fail_after:
            raise OSError("the source failed")
        import threading

        self.threads.add(threading.current_thread().name)
        return super().read_ranges(ranges)


@pytest.fixture
def small_pieces(monkeypatch):
    import oxbow._polars as plugin

    monkeypatch.setattr(plugin, "PARTITION_BYTES", 4 << 10)


def test_large_reads_run_on_threads_in_order(fixtures, small_pieces):
    source = Recording(fixtures / "partition" / "multi.bam")
    bam = ox.BamFile(source, index=fixtures / "partition" / "multi.bam.bai")
    eager = pl.from_arrow(bam.read())
    source.threads.clear()
    lazy = bam.to_polars(lazy=True, threads=4).collect()
    assert lazy.equals(eager), "every row, in file order"
    assert len({t for t in source.threads if t.startswith("oxbow-polars")}) > 1, (
        source.threads
    )
    f = (pl.col("chrom") == "c1") & (pl.col("start") > 100_000)
    assert (
        bam.to_polars(lazy=True, threads=4).filter(f).collect().equals(eager.filter(f))
    )
    # One thread reads one stream.
    source.threads.clear()
    assert bam.to_polars(lazy=True, threads=1).collect().equals(eager)
    assert not any(t.startswith("oxbow-polars") for t in source.threads)


def test_a_failing_read_raises_and_stops_the_threads(fixtures, small_pieces):
    import threading

    before = threading.active_count()
    source = Recording(fixtures / "partition" / "multi.bam", fail_after=6)
    bam = ox.BamFile(source, index=fixtures / "partition" / "multi.bam.bai")
    with pytest.raises(OSError, match="the source failed"):
        bam.to_polars(lazy=True, threads=4).collect()
    assert threading.active_count() <= before


_FAILING_READ = """
import sys
import oxbow as ox
from oxbow import io as oxio

fixtures = sys.argv[1]
data = open(fixtures + "/partition/multi.bam", "rb").read()
calls = {"n": 0, "fail": None}


def read(start, end):
    calls["n"] += 1
    if calls["n"] == calls["fail"]:
        raise OSError("a read that failed")
    return data[start:end]


bam = ox.BamFile(
    oxio.RangeFunction(read, size=len(data), window=16 << 10),
    index=fixtures + "/partition/multi.bam.bai",
)
for fail in [1, 3]:
    calls["n"], calls["fail"] = 0, fail
    try:
        bam.to_polars(threads=1, batch_size=50)
    except OSError as e:
        assert str(e) == "a read that failed", e
    else:
        raise AssertionError("the failed read was not raised")
    # The data source is still usable after the failure.
    assert len(bam.schema) > 0
# Discovery reads the first rows of the first contig: its first read fails.
calls["n"], calls["fail"] = 0, 1
try:
    bam.discover_tags(scan_rows=100)
except OSError as e:
    assert str(e) == "a read that failed", e
else:
    raise AssertionError("discovery did not raise the failed read")
print("ok")
"""


def test_a_failed_read_is_raised_once(fixtures):
    """A read that fails partway through is raised, rather than read again
    from the start (which returned its first rows twice), and leaves the
    data source usable. It runs in its own process: the failure once
    crashed the interpreter on the next call into the extension."""
    import subprocess
    import sys

    run = subprocess.run(
        [sys.executable, "-c", _FAILING_READ, str(fixtures)],
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert run.returncode == 0 and run.stdout.strip() == "ok", run.stderr[-2000:]


# The conditions under which a lazy query is narrowed and split, as the
# Notes of to_polars state them.


@pytest.fixture
def plans(monkeypatch):
    """The (n, min_bytes, partitions planned) of each plan a lazy read makes."""
    import oxbow._polars as plugin

    seen = []
    original = plugin._plan

    def spy(table, query, n, min_bytes=0):
        planned = original(table, query, n, min_bytes)
        seen.append((n, min_bytes, len(planned)))
        return planned

    monkeypatch.setattr(plugin, "_plan", spy)
    return seen


def test_declared_regions_bound_a_lazy_filter(bam):
    c1 = bam.with_regions("c1")
    bam.source.read = 0
    c1.read()
    region = bam.source.read
    bam.source.read = 0
    out = c1.to_polars(lazy=True, threads=1).filter(pl.col("chrom") == "c2").collect()
    assert out.height == 0
    assert bam.source.read == region


def test_a_declared_n_alone_has_no_minimum_size(bam, plans):
    out = bam.with_partitions(4).to_polars(lazy=True, threads=4).collect()
    assert out.height == bam.read().num_rows
    # Four partitions of the placed reads, and one of the unplaced reads.
    assert plans == [(4, 0, 5)]
    plans.clear()
    bam.with_partitions(min_bytes=1 << 10).to_polars(lazy=True, threads=4).collect()
    assert plans[0][:2] == (1 << 20, 1 << 10)
    plans.clear()
    bam.to_polars(lazy=True, threads=4).collect()
    assert plans[0][:2] == (1 << 20, 16 << 20)


def test_a_limit_or_one_thread_reads_one_stream(bam, plans):
    bam.to_polars(lazy=True, threads=4).head(5).collect()
    bam.to_polars(lazy=True, threads=1).collect()
    assert plans == []


@pytest.mark.parametrize("declare", ["unplaced", "partition"])
def test_unplaced_and_a_partition_read_one_stream(bam, plans, declare):
    if declare == "unplaced":
        reader = bam.with_regions(ox.unplaced())
    else:
        reader = bam.with_partitions(4).partition(1)
    f = pl.col("start").is_null() | (pl.col("start") > 100_000)
    lazy = reader.to_polars(lazy=True, threads=4).filter(f).collect()
    assert lazy.equals(pl.from_arrow(reader.read()).filter(f))
    assert plans == []
