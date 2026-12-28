"""Ox.merge joins the adjacent equal bins of a run-form result."""

from __future__ import annotations

import itertools

import pyarrow as pa
import pyarrow.compute as pc
import pytest

import oxbow as ox


def _spans(t: pa.Table) -> list[tuple[object, object, object]]:
    return list(
        zip(
            t.column("chrom").cast(pa.string()).to_pylist(),
            t.column("start").to_pylist(),
            t.column("end").to_pylist(),
            strict=True,
        )
    )


def test_a_disjoin_depth_merges_into_bedgraph_runs(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    reads = bam.read(columns=["chrom", "start", "end"])
    depth = ox.rasterize(reads, grid=ox.disjoin(reads), aggregates="count")
    runs = ox.merge(depth, drop_gaps=True)
    # Covered runs only (bedtools -bg), adjacent ones of different depth
    # apart, and no two touching runs of the same depth.
    assert pc.min(runs.column("count")).as_py() > 0
    rows = list(zip(_spans(runs), runs.column("count").to_pylist(), strict=True))
    for (a, x), (b, y) in itertools.pairwise(rows):
        assert not (a[0] == b[0] and a[2] == b[1] and x == y)
    # The runs cover the union of the reads.
    assert ox.union(runs) == ox.union(reads)
    # Without drop_gaps, every bin is covered (bedtools -bga).
    every = ox.merge(depth)
    assert ox.union(every) == ox.union(depth)
    assert 0 in every.column("count").to_pylist()


def test_a_bigwig_at_one_base_merges_into_its_runs(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw").with_regions(
        ("chr21", 9_486_000, 10_400_000)
    )
    signal = bw.read()
    zones = {"chrom": ["chr21"], "start": [9_486_000], "end": [10_400_000]}
    bins = ox.resample(
        bw,
        grid=ox.grid(zones, bin_size=1),
        signal="value",
        statistics=["value", "bases_covered"],
    )
    runs = ox.merge(bins, drop_gaps=True)
    # The file's runs, joined where they touch and are equal.
    want = []
    for c, s, e, v in zip(
        signal.column("chrom").cast(pa.string()).to_pylist(),
        signal.column("start").to_pylist(),
        signal.column("end").to_pylist(),
        signal.column("value").to_pylist(),
        strict=True,
    ):
        if want and want[-1][0] == c and want[-1][2] == s and want[-1][3] == v:
            want[-1][2] = e
        else:
            want.append([c, s, e, v])
    got = [
        [c, s, e, v]
        for (c, s, e), v in zip(
            _spans(runs), runs.column("value").to_pylist(), strict=True
        )
    ]
    assert got == want


def test_what_a_gap_is():
    t = pa.table(
        {"chrom": ["a", "a"], "start": [0, 10], "end": [5, 15], "w": [0.0, 2.0]}
    )
    g = ox.grid(contigs=[("a", 20)], bin_size=5)
    # A bin with sum 0 and count 1 is not a gap.
    both = ox.rasterize(t, grid=g, aggregates=["count", ("sum", "w")])
    assert _spans(ox.merge(both, drop_gaps=True)) == [("a", 0, 5), ("a", 10, 15)]
    # A bin whose only statistic is a sum of 0 is a gap, as documented.
    only_sum = ox.rasterize(t, grid=g, aggregates=[("sum", "w")])
    assert _spans(ox.merge(only_sum, drop_gaps=True)) == [("a", 10, 15)]


def test_bins_past_the_contig_end_are_gaps():
    sig = pa.table({"chrom": ["a"], "start": [0], "end": [12], "value": [2.0]})
    zones = {"chrom": ["a"], "start": [0], "end": [20]}
    g = ox.Grid._of(ox.grid(zones, bins=4)._core.check_contigs([("a", 12)]))
    out = ox.resample(sig, grid=g, signal="value", statistics=["mean", "bases_covered"])
    runs = ox.merge(out, drop_gaps=True)
    assert _spans(runs) == [("a", 0, 10), ("a", 10, 15)]
    assert runs.column("bases_covered").to_pylist() == [5, 2]


def test_merge_keeps_zones_apart_by_zone_id():
    zones = {"chrom": ["a", "a"], "start": [0, 10], "end": [10, 20]}
    t = pa.table({"chrom": ["a"], "start": [0], "end": [20]})
    keyed = ox.rasterize(
        t, grid=ox.grid(zones, bins=2).with_zone_id().with_bin(), aggregates="count"
    )
    out = ox.merge(keyed)
    assert _spans(out) == [("a", 0, 10), ("a", 10, 20)]
    assert out.column_names == ["zone_id", "chrom", "start", "end", "count"]
    # Without zone_id, zones that touch end to end merge.
    plain = ox.rasterize(t, grid=ox.grid(zones, bins=2), aggregates="count")
    assert _spans(ox.merge(plain)) == [("a", 0, 20)]


def test_a_stream_merges_as_it_is_read(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    reads = bam.read(columns=["chrom", "start", "end"])
    depth = ox.rasterize(reads, grid=ox.disjoin(reads), aggregates="count")
    want = ox.merge(depth)
    for size in [1, 2, 7]:
        stream = pa.RecordBatchReader.from_batches(
            depth.schema, depth.to_batches(max_chunksize=size)
        )
        got = ox.merge(stream, stream=True)
        assert isinstance(got, pa.RecordBatchReader)
        assert got.read_all().to_pylist() == want.to_pylist(), size


def test_merge_takes_run_form_only():
    zones = {"chrom": ["a"], "start": [0], "end": [10]}
    t = pa.table({"chrom": ["a"], "start": [0], "end": [5]})
    zf = ox.rasterize(t, grid=ox.grid(zones, bins=2).as_zones(), aggregates="count")
    with pytest.raises(ValueError, match="merge takes a run-form result"):
        ox.merge(zf)
    with pytest.raises(ValueError, match='no column "chrom"'):
        ox.merge(pa.table({"x": [1]}))
