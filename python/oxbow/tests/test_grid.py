"""The grid value: ox.grid, ox.disjoin and the Grid methods, and the
shape of the results over a grid."""

from __future__ import annotations

import itertools
import warnings
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pytest

import oxbow as ox

# Two zones of width 20 and 15 on c, one on the - strand, with edges.
ZONES = pa.table(
    {
        "chrom": ["c", "c", "d"],
        "start": [0, 30, 5],
        "end": [20, 45, 20],
        "strand": ["+", "-", "+"],
        "breaks": pa.array([[0, 5, 20], [30, 40, 45], [5, 20]], pa.list_(pa.int64())),
    }
)
CONTIGS = [("c", 50), ("d", 25)]

MEMBERS = pa.table(
    {
        "chrom": ["c", "c", "c", "d"],
        "start": [0, 5, 32, 6],
        "end": [10, 15, 44, 9],
        "w": [1.0, 2.0, 3.0, 4.0],
    }
)
SIGNAL = pa.table(
    {
        "chrom": ["c", "c", "c", "d"],
        "start": [0, 10, 30, 5],
        "end": [10, 20, 45, 20],
        "value": pa.array([1.0, 2.0, 3.0, 4.0], pa.float32()),
        "v2": [5.0, 6.0, 7.0, 8.0],
    }
)
SUMMARIES = pa.table(
    {
        "chrom": ["c", "c", "d"],
        "start": [0, 30, 5],
        "end": [20, 45, 20],
        "bases_covered": [20, 15, 15],
        "nan_count": pa.array([None, None, None], pa.int64()),
        "min": [1.0, 3.0, 4.0],
        "max": [2.0, 3.0, 4.0],
        "sum": [30.0, 45.0, 60.0],
        "sum_squares": [50.0, 135.0, 240.0],
    }
)


def _warned(call):
    """A call's result, and the messages of the warnings it gave."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = call()
    return out, [str(x.message) for x in w]


def _grids() -> dict[str, ox.Grid]:
    return {
        "bins": ox.grid(ZONES, bins=4),
        "bin_size": ox.grid(ZONES, bin_size=6),
        "edges": ox.grid(ZONES, edges="breaks"),
        "oriented": ox.grid(ZONES, bins=4, orient="strand"),
        "contigs": ox.grid(contigs=CONTIGS, bin_size=10),
        "disjoin": ox.disjoin(MEMBERS),
        "zone_disjoin": ox.disjoin(MEMBERS, ZONES, orient="strand"),
    }


_CALLS = {
    "rasterize": lambda data, g: ox.rasterize(
        data, grid=g, aggregates=["count", ("sum", "w")]
    ),
    "resample": lambda data, g: ox.resample(
        data, grid=g, signal="value", statistics=["mean", "max"]
    ),
    "resample_two": lambda data, g: ox.resample(
        data, grid=g, signal=["value", "v2"], statistics=["mean", "mean0"]
    ),
    "resample_summaries": lambda data, g: ox.resample_summaries(
        data, grid=g, statistics=["mean", "bases_covered"]
    ),
}
_INPUTS = {
    "rasterize": MEMBERS,
    "resample": SIGNAL,
    "resample_two": SIGNAL,
    "resample_summaries": SUMMARIES,
}
_SHAPES = {
    "runs": lambda g: g.as_runs(),
    "zones": lambda g: g.as_zones(),
    "coords": lambda g: g.as_zones(coords=True),
}
_KEYS = {
    "none": lambda g: g,
    "zone_id": lambda g: g.with_zone_id(),
    "bin": lambda g: g.with_bin(),
    "both": lambda g: g.with_zone_id().with_bin(),
}


@pytest.mark.parametrize(
    "call, kind, shape, keys",
    list(itertools.product(_CALLS, _grids(), _SHAPES, _KEYS)),
)
def test_schema_equals_for_empty_and_full_inputs(call, kind, shape, keys):
    """The output schema depends on the grid, the request and the input's
    schema only, never on the data, metadata included."""
    g = _KEYS[keys](_SHAPES[shape](_grids()[kind]))
    data = _INPUTS[call]
    full = _CALLS[call](data, g)
    empty = _CALLS[call](data.slice(0, 0), g)
    assert full.num_rows > 0 and empty.num_rows == full.num_rows
    assert full.schema.equals(empty.schema, check_metadata=True)
    assert full.schema.metadata == empty.schema.metadata


_STATS = {
    "rasterize": ["count", "sum"],
    "resample": ["mean", "max"],
    "resample_two": ["value", "v2"],
    "resample_summaries": ["mean", "bases_covered"],
}


@pytest.mark.parametrize(
    "call, kind, shape, keys",
    list(itertools.product(_CALLS, _grids(), _SHAPES, _KEYS)),
)
def test_to_arrow_is_a_result_without_its_statistics(call, kind, shape, keys):
    """A grid's table has the rows, the other columns, their order and the
    metadata of any result over the grid."""
    g = _KEYS[keys](_SHAPES[shape](_grids()[kind]))
    out = _CALLS[call](_INPUTS[call], g)
    assert set(_STATS[call]) <= set(out.column_names)
    want = out.drop_columns(_STATS[call])
    got = g.to_arrow()
    assert got.equals(want, check_metadata=True)


def test_as_zones_then_as_runs_is_the_original():
    for g in _grids().values():
        for back in [g.as_zones().as_runs(), g.as_zones(coords=True).as_runs()]:
            assert repr(back) == repr(g)
            assert back.to_arrow().equals(g.to_arrow())
            assert ox.rasterize(MEMBERS, grid=back, aggregates="count").equals(
                ox.rasterize(MEMBERS, grid=g, aggregates="count")
            )


def test_zone_id_survives_both_switches():
    g = ox.grid(ZONES, bins=2).with_zone_id()
    for h in [g.as_zones(), g.as_zones().as_runs(), g.as_runs().as_zones(coords=True)]:
        assert "zone_id" in repr(h)
        assert h.to_arrow().column_names[0] == "zone_id"
        out = ox.rasterize(MEMBERS, grid=h, aggregates="count")
        assert out.column_names[0] == "zone_id"
    zf = ox.rasterize(MEMBERS, grid=g.as_zones(), aggregates="count")
    assert zf.column("zone_id").to_pylist() == [0, 1, 2]
    # bin survives the switches too, as a run-form column only.
    b = ox.grid(ZONES, bins=2).with_bin()
    assert (
        "bin"
        not in ox.rasterize(MEMBERS, grid=b.as_zones(), aggregates="count").column_names
    )
    assert (
        "bin"
        in ox.rasterize(
            MEMBERS, grid=b.as_zones().as_runs(), aggregates="count"
        ).column_names
    )


def test_with_bin_numbers_from_0_in_the_zones_orientation():
    g = ox.grid(ZONES, bins=3, orient="strand").with_zone_id().with_bin()
    t = g.to_arrow()
    assert t.column("bin").to_pylist() == [0, 1, 2] * 3
    rows = t.to_pylist()
    # Zone 1 is on the - strand: its bin 0 is the one at its genomic end.
    minus = [r for r in rows if r["zone_id"] == 1]
    assert minus[0]["end"] == 45 and minus[-1]["start"] == 30
    plus = [r for r in rows if r["zone_id"] == 0]
    assert plus[0]["start"] == 0 and plus[-1]["end"] == 20
    out = ox.rasterize(MEMBERS, grid=g, aggregates="count")
    assert t.column_names == ["zone_id", "bin", "chrom", "start", "end"]
    assert out.drop_columns(["count"]).equals(t)


def test_zone_id_and_bin_are_unique_on_zero_width_bins():
    zones = {"chrom": ["c", "c"], "start": [0, 10], "end": [3, 13]}
    t = ox.grid(zones, bins=10).with_zone_id().with_bin().to_arrow()
    assert t.num_rows == 20
    keys = list(zip(t.column("zone_id").to_pylist(), t.column("bin").to_pylist()))
    assert len(set(keys)) == 20
    assert any(r["start"] == r["end"] for r in t.to_pylist()), "zero-width bins"
    out = ox.rasterize(
        MEMBERS,
        grid=ox.grid(zones, bins=10).with_zone_id().with_bin(),
        aggregates="count",
    )
    assert len(set(zip(out["zone_id"].to_pylist(), out["bin"].to_pylist()))) == 20


def test_a_minus_zone_runs_in_reverse_genomic_order():
    zones = {"chrom": ["c"], "start": [30], "end": [45], "strand": ["-"]}
    g = ox.grid(zones, bin_size=5, orient="strand")
    out = ox.resample(SIGNAL, grid=g, signal="value", statistics="mean")
    assert out.column("start").to_pylist() == [40, 35, 30]
    assert out.column("end").to_pylist() == [45, 40, 35]
    # Run form has no reversed column.
    assert out.column_names == ["chrom", "start", "end", "mean"]
    zf = ox.resample(SIGNAL, grid=g.as_zones(), signal="value", statistics="mean")
    assert zf.column("reversed").to_pylist() == [True]


def test_bins_run_form_reshapes_to_the_zone_matrix():
    n = 4
    g = ox.grid(ZONES, bins=n, orient="strand")
    runs = ox.rasterize(MEMBERS, grid=g, aggregates=[("sum", "w"), "count"])
    zones = ox.rasterize(MEMBERS, grid=g.as_zones(), aggregates=[("sum", "w"), "count"])
    for name in ["sum", "count"]:
        matrix = runs[name].to_numpy(zero_copy_only=False).reshape(-1, n)
        assert np.array_equal(matrix, np.array(zones[name].to_pylist()))


class _Counted(ox.io.LocalFile):
    """A local file that counts its reads."""

    calls = 0

    def read_ranges(self, ranges):
        self.calls += 1
        return super().read_ranges(ranges)


def test_a_zone_on_a_missing_contig_fails_before_any_read(fixtures):
    source = _Counted(fixtures / "sample.bam")
    bam = ox.BamFile(source, index=fixtures / "sample.bam.bai")
    assert bam._core.contigs_complete()
    opened = source.calls
    # The header names chr1, chr2, ...; "1" is not among them.
    g = ox.grid({"chrom": ["chr1", "1"], "start": [0, 0], "end": [10, 10]}, bins=1)
    for call in [
        lambda: ox.rasterize(bam, grid=g, aggregates="count"),
        lambda: ox.resample(bam, grid=g, signal="mapping_quality", statistics="mean"),
        lambda: ox.resample_summaries(bam, grid=g, statistics="mean"),
    ]:
        with pytest.raises(ValueError, match=r'^zone 1: unknown contig "1"'):
            call()
    assert source.calls == opened, "nothing was read"
    # The same check on a bigWig, through ox.slice.
    bw = ox.BigWigFile(fixtures / "sample.bw")
    with pytest.raises(ValueError, match=r'^zone 0: unknown contig "chr1"'):
        ox.slice(bw, {"chrom": ["chr1"], "start": [0], "end": [4]}, signal="value")
    # A contig grid of other contigs is checked the same way.
    with pytest.raises(ValueError, match="unknown contig"):
        ox.rasterize(bam, grid=ox.grid(contigs=[("x", 10)], bins=1), aggregates="count")
    # ox.disjoin checks its zones against the reader's header before it
    # reads the reader.
    zones = {"chrom": ["1"], "start": [0], "end": [10]}
    with pytest.raises(
        ValueError, match=r'^zone 0: unknown contig "1"; the input\'s contigs'
    ):
        ox.disjoin(bam, zones)
    assert source.calls == opened, "nothing was read"


def test_a_reader_is_read_when_its_contigs_hold_the_zones(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    region = bam.with_regions(("chr1", 10_000, 11_000))
    g = ox.grid({"chrom": ["chr1"], "start": [10_000], "end": [11_000]}, bins=1)
    got = ox.rasterize(region, grid=g, aggregates="count")
    assert got.equals(ox.rasterize(region.read(), grid=g, aggregates="count"))
    assert got.column("count").to_pylist()[0] > 0


def test_an_incomplete_contig_list_is_not_checked(tmp_path):
    path = tmp_path / "x.bed"
    path.write_text("chrA\t0\t10\nchrB\t5\t15\n")
    bed = ox.BedFile(path)
    assert not bed._core.contigs_complete()
    # A zone on a contig that the header does not list still has its rows.
    g = ox.grid({"chrom": ["chrB"], "start": [0], "end": [20]}, bins=1)
    assert ox.rasterize(bed, grid=g, aggregates="count").column(
        "count"
    ).to_pylist() == [1]
    # A zone-less disjoin of the reader keeps the rows on every contig.
    d = ox.disjoin(bed).to_arrow()
    assert d.to_pydict() == {
        "chrom": ["chrA", "chrB", "chrB"],
        "start": [0, 0, 5],
        "end": [10, 5, 15],
    }


def _member_disjoin(t: pa.Table, contigs) -> list[tuple[str, int, int]]:
    """The disjoin, computed here: each listed contig from 0 to its
    length, cut at the members' starts and ends inside it."""
    out = []
    for chrom, length in contigs:
        rows = [r for r in t.to_pylist() if r["chrom"] == chrom]
        cuts = {0, length}
        for r in rows:
            cuts |= {min(max(r["start"], 0), length), min(max(r["end"], 0), length)}
        pts = sorted(cuts)
        out += [(chrom, a, b) for a, b in itertools.pairwise(pts)]
    return out


def test_disjoin_equals_the_member_disjoin(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    t = bam.with_regions("chr1:10,001-11,000").read(columns=["chrom", "start", "end"])
    contigs = [("chr1", 248956422)]
    g = ox.disjoin(t, contigs=contigs)
    bins = g.to_arrow()
    got = list(
        zip(
            bins["chrom"].to_pylist(),
            bins["start"].to_pylist(),
            bins["end"].to_pylist(),
        )
    )
    assert got == _member_disjoin(t, contigs)
    # The depth over it, as pysam's coverage would give: each bin's count is
    # the number of reads that overlap it.
    depth = ox.rasterize(t, grid=g, aggregates="count")
    rows = t.to_pylist()
    want = [sum(1 for r in rows if r["start"] < e and s < r["end"]) for _, s, e in got]
    assert depth.column("count").to_pylist() == want
    # Literal cases.
    m = pa.table(
        {
            "chrom": ["c", "c", "c", "c"],
            "start": [0, 5, 20, 90],
            "end": [10, 15, 20, 120],
        }
    )
    d = ox.disjoin(m, contigs=[("c", 100)])
    assert d.to_arrow()["start"].to_pylist() == [0, 5, 10, 15, 90]
    out, w = _warned(lambda: ox.rasterize(m, grid=d, aggregates="count"))
    assert out["count"].to_pylist() == [1, 2, 1, 0, 1]
    assert w == ["input rows: 1 extend past their contig and were cut to it"], (
        "the row past the contig is cut to it"
    )


def test_a_zoneless_disjoin_ends_at_the_header_length(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    chr1 = dict(bam.contigs)["chr1"]
    region = bam.with_regions(("chr1", 10_000, 11_000))
    bins = ox.disjoin(region).to_arrow()
    on_chr1 = [r for r in bins.to_pylist() if r["chrom"] == "chr1"]
    assert on_chr1[-1]["end"] == chr1
    # Every contig of the header is a zone, in the header's order.
    assert bins["chrom"].unique().cast(pa.string()).to_pylist() == [
        c for c, _ in bam.contigs
    ]
    # A plain table ends at its last end on each contig.
    t = region.read(columns=["chrom", "start", "end"])
    ends = ox.disjoin(t).to_arrow()["end"].to_pylist()
    assert ends[-1] == pc.max(t["end"]).as_py()


def test_a_zone_grid_over_a_reader_takes_the_header_lengths(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    chr1 = dict(bam.contigs)["chr1"]
    # A zone that runs past the contig, and a member past its end. The one
    # contig check gives the grid the header's length, so the member is
    # cut and the bin past the end is empty.
    g = ox.grid(
        {"chrom": ["chr1"], "start": [chr1 - 10], "end": [chr1 + 10]}, bin_size=10
    )
    checked = ox.Grid._of(g._core.check_contigs(bam.contigs))
    x = {"chrom": ["chr1"], "start": [chr1 - 5], "end": [chr1 + 5]}
    out, w = _warned(lambda: ox.rasterize(x, grid=checked, aggregates="bases_covered"))
    assert (out["bases_covered"].to_pylist(), w) == (
        [5, 0],
        ["input rows: 1 extend past their contig and were cut to it"],
    )
    out, w = _warned(lambda: ox.rasterize(x, grid=g, aggregates="bases_covered"))
    assert (out["bases_covered"].to_pylist(), w) == ([5, 5], [])


def test_a_zone_grid_cuts_where_the_disjoin_does():
    # One member past the end of a contig of length 8.
    x = {"chrom": ["chr1"], "start": [2], "end": [12]}
    z = {"chrom": ["chr1"], "start": [0], "end": [12]}
    d = ox.disjoin(x, z, contigs=[("chr1", 8)])
    out, w = _warned(lambda: ox.rasterize(x, grid=d, aggregates="bases_covered"))
    assert (out["bases_covered"].to_pylist(), w) == (
        [0, 6, 0],
        ["input rows: 1 extend past their contig and were cut to it"],
    )
    # An in-memory table has no contig list, so a zone grid cannot cut.
    out, w = _warned(
        lambda: ox.rasterize(x, grid=ox.grid(z, bin_size=4), aggregates="bases_covered")
    )
    assert (out["bases_covered"].to_pylist(), w) == ([2, 4, 4], [])


def test_disjoin_checks_the_defining_schema_and_names_the_row():
    empty = pa.table({"x": pa.array([], pa.int64())})
    with pytest.raises(ValueError, match='the defining table has no column "chrom"'):
        ox.disjoin(empty)
    good = pa.table({"chrom": ["c", "c"], "start": [0, 1], "end": [5, 6]})
    bad = pa.table({"chrom": ["c"], "start": [9], "end": [5]})
    with pytest.raises(
        ValueError, match="defining table row 2: end 5 is before start 9"
    ):
        ox.disjoin(pa.concat_tables([good, bad]))


def test_large_bin_sizes():
    z = {"chrom": ["c"], "start": [0], "end": [10]}
    big = 2**63 - 1
    assert ox.grid(z, bin_size=big).to_arrow().to_pydict() == {
        "chrom": ["c"],
        "start": [0],
        "end": [10],
    }
    with pytest.raises(ValueError, match="bin_size"):
        ox.grid(z, bin_size=2**63)
    with pytest.raises(ValueError, match="bin_size"):
        ox.grid(z, bin_size=2**64 - 1)
    with pytest.raises(ValueError, match="bins must be at most 2147483647"):
        ox.grid(z, bins=2**31)


def test_a_copy_of_a_grid_is_the_grid():
    import copy

    g = ox.grid(ZONES, bins=2).with_zone_id()
    assert copy.copy(g) is g
    assert copy.deepcopy([g])[0] is g


def test_results_have_no_schema_label():
    for kind, base in _grids().items():
        for g in (
            base,
            base.with_zone_id(),
            base.as_zones(),
            base.as_zones(coords=True),
        ):
            out = ox.resample(SIGNAL, grid=g, signal="value", statistics="mean")
            assert not out.schema.metadata, kind


def test_edges_or_disjoin_zone_form_without_coords():
    grids = _grids()
    for kind in ["edges", "disjoin", "zone_disjoin"]:
        out = ox.resample(
            SIGNAL, grid=grids[kind].as_zones(), signal="value", statistics="mean"
        )
        assert pa.types.is_large_list(out.schema.field("mean").type)
        assert not {"bin_size", "block_starts", "starts", "ends"} & set(
            out.column_names
        )


def test_zone_form_columns_and_list_types():
    grids = _grids()

    def out(g):
        return ox.rasterize(MEMBERS, grid=g, aggregates="count")

    b = out(grids["bins"].as_zones())
    assert b.column_names == ["chrom", "start", "end", "count"]
    assert b.schema.field("count").type == pa.list_(pa.field("item", pa.int64()), 4)
    s = out(grids["bin_size"].as_zones())
    assert s.column_names == ["chrom", "start", "end", "bin_size", "count"]
    assert s.column("bin_size").to_pylist() == [6, 6, 6]
    assert pa.types.is_large_list(s.schema.field("count").type)
    o = out(grids["oriented"].as_zones().with_zone_id())
    assert o.column_names == ["zone_id", "chrom", "start", "end", "reversed", "count"]


def test_coords_give_starts_and_ends_and_no_bin_size():
    g = ox.grid(ZONES, bin_size=6).as_zones(coords=True)
    out = ox.resample(SIGNAL, grid=g, signal="value", statistics="mean")
    assert out.column_names == ["chrom", "start", "end", "starts", "ends", "mean"]
    assert out.column("starts").to_pylist()[0] == [0, 6, 12, 18]
    assert out.column("ends").to_pylist()[0] == [6, 12, 18, 20]
    zones = g.to_arrow()
    assert zones.column_names == ["chrom", "start", "end", "starts", "ends"]
    assert zones.column("starts").equals(out.column("starts"))
    runs = g.as_runs().to_arrow()
    assert runs["start"].to_pylist()[:4] == out.column("starts").to_pylist()[0]


def test_bin_size_is_the_smallest_bin():
    assert ox.grid(ZONES, bin_size=6).bin_size == 6
    assert ox.grid(contigs=CONTIGS, bin_size=7).bin_size == 7
    # The smallest bin width: 15 // 4 on the zone [5, 20).
    assert ox.grid(ZONES, bins=4).bin_size == 3
    assert ox.grid(ZONES, edges="breaks").bin_size == 5
    with pytest.raises(ValueError, match="a disjoin grid has no bin size"):
        _ = ox.disjoin(MEMBERS).bin_size
    empty = ZONES.slice(0, 0)
    with pytest.raises(ValueError, match="the grid has no bins"):
        _ = ox.grid(empty, bins=2).bin_size


def test_grid_is_immutable_and_has_no_public_constructor():
    g = ox.grid(ZONES, bins=2)
    for h in [g.as_zones(), g.with_zone_id(), g.with_bin(), g.as_runs()]:
        assert h is not g
    assert repr(g) == "Grid(bins=2, 3 zones, runs)"
    with pytest.raises(TypeError, match="ox.grid"):
        ox.Grid()
    with pytest.raises(AttributeError):
        g.bin_size = 3  # pyright: ignore[reportAttributeAccessIssue] -- wrong on purpose
    with pytest.raises(AttributeError):
        g.x = 1
    assert isinstance(g, ox.Grid) and isinstance(ox.disjoin(MEMBERS), ox.Grid)


def test_grid_arguments():
    shape = "give exactly one of bins, bin_size and edges"
    with pytest.raises(ValueError, match=shape):
        ox.grid(ZONES)
    with pytest.raises(ValueError, match=shape):
        ox.grid(ZONES, bins=2, edges="breaks")
    with pytest.raises(ValueError, match="not both"):
        ox.grid(ZONES, contigs=CONTIGS, bins=2)  # pyright: ignore[reportArgumentType] -- wrong on purpose
    with pytest.raises(ValueError, match="needs contigs"):
        ox.grid(bins=2)  # pyright: ignore[reportCallIssue] -- wrong on purpose
    with pytest.raises(ValueError, match="orientation"):
        ox.grid(contigs=CONTIGS, bins=2, orient="strand")  # pyright: ignore[reportCallIssue] -- wrong on purpose
    with pytest.raises(ValueError, match="edges"):
        ox.grid(contigs=CONTIGS, edges="breaks")  # pyright: ignore[reportCallIssue] -- wrong on purpose
    with pytest.raises(ValueError, match="at least 1"):
        ox.grid(ZONES, bins=0)
    with pytest.raises(TypeError, match="must be an int"):
        ox.grid(ZONES, bins=True)
    # Zone errors are raised by ox.grid and name the row.
    stranded = {"chrom": ["c"], "start": [0], "end": [5], "strand": ["x"]}
    with pytest.raises(ValueError, match="^zone 0: strand must be"):
        ox.grid(stranded, bins=1, orient="strand")
    bad = {"chrom": ["c", "c"], "start": [0, 9], "end": [5, 4]}
    with pytest.raises(ValueError, match="^zone 1: end 4 is before start 9"):
        ox.grid(bad, bins=1)
    # grid= takes a Grid only, and the old arguments are gone.
    for g in [{"bins": 2}, "disjoin", None]:
        with pytest.raises(TypeError, match="grid must be a Grid"):
            ox.rasterize(MEMBERS, grid=g, aggregates="count")
    for name in ["zones", "layout", "orient", "contigs"]:
        with pytest.raises(TypeError, match=name):
            kw: dict[str, Any] = {name: None}
            ox.rasterize(MEMBERS, grid=ox.grid(ZONES, bins=2), aggregates="count", **kw)


def test_repr():
    assert (
        repr(ox.grid(contigs=CONTIGS, bin_size=10))
        == "Grid(bin_size=10, 2 contigs, runs)"
    )
    assert (
        repr(
            ox.grid(ZONES, bins=4, orient="strand")
            .as_zones(coords=True)
            .with_zone_id()
            .with_bin()
        )
        == 'Grid(bins=4, 3 zones, orient="strand", zones(coords), zone_id, bin)'
    )
    assert repr(ox.grid(ZONES, edges="breaks")) == 'Grid(edges="breaks", 3 zones, runs)'
    assert repr(ox.disjoin(MEMBERS)) == "Grid(disjoin, 2 contigs, runs)"
