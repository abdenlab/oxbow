"""Slicing signal: the kernel on a small
table, and ox.slice of a bigWig against pybigtools' per-base values."""

import math

import pyarrow as pa
import pytest
from _arrow import struct_type

import oxbow as ox

CONTIGS = [("c1", 20), ("c2", 10)]


def signal_table():
    # c1: [0,5)=1, [5,8)=2, gap, [10,20)=3 ; c2: [2,4)=9
    return pa.table(
        {
            "chrom": ["c1", "c1", "c1", "c2"],
            "start": [0, 5, 10, 2],
            "end": [5, 8, 20, 4],
            "value": pa.array([1.0, 2.0, 3.0, 9.0], pa.float32()),
            "count": pa.array([1, 2, 3, 9], pa.int32()),
        }
    )


def test_slices_keep_type_and_orient():
    sig = signal_table()
    zones = pa.table(
        {
            "chrom": ["c1", "c1", "c2"],
            "start": [3, 6, 0],
            "end": [7, 10, 4],
            "strand": ["+", "-", "+"],
            "tag": [1, 2, 3],
        }
    )
    t = ox.slice(sig, zones, signal=["value"])
    # A bin_size = 1 zone-form grid, without zone_id or bin_size.
    assert t.column_names == ["chrom", "start", "end", "value"]
    f = t.schema.field("value")
    assert pa.types.is_large_list(f.type) and f.type.value_type == pa.float32()
    assert not f.metadata, "no fill keys"
    assert t.column("value").to_pylist() == [
        [1.0, 1.0, 2.0, 2.0],
        [2.0, 2.0, None, None],
        [None, None, 9.0, 9.0],
    ]
    # Oriented: the `-` zone is read reversed, and `reversed` says so. No
    # zone column is copied.
    o = ox.slice(sig, zones, signal=["value"], orient="strand")
    assert o.column_names == ["chrom", "start", "end", "reversed", "value"]
    assert o.column("value").to_pylist()[1] == [None, None, 2.0, 2.0]
    assert o.column("reversed").to_pylist() == [False, True, False]
    # Two value columns: a struct per column, each keeping its type.
    both = ox.slice(sig, zones, signal=["value", "count"])
    assert [x.name for x in struct_type(both.schema, "count")] == ["value"]
    count_type = struct_type(both.schema, "count").field("value").type
    assert isinstance(count_type, pa.LargeListType)
    assert count_type.value_type == pa.int32()
    assert [r["value"] for r in both.column("count").to_pylist()] == [
        [1, 1, 2, 2],
        [2, 2, None, None],
        [None, None, 9, 9],
    ]


def test_fill_keys_of_the_input_are_not_copied():
    # An input field's composeq:fill and composeq:fill_oob are
    # stripped; its other metadata is kept.
    sig = signal_table()
    meta = {b"composeq:fill": b"0", b"composeq:fill_oob": b"NaN", b"unit": b"x"}
    i = sig.schema.get_field_index("value")
    sig = sig.cast(sig.schema.set(i, sig.schema.field("value").with_metadata(meta)))
    zones = {"chrom": ["c1"], "start": [3], "end": [7]}
    # Zone form writes no field metadata; run form's value keeps the rest.
    t = ox.slice(sig, zones, signal=["value"])
    assert not t.schema.field("value").metadata
    g = ox.grid(zones, bins=2)
    runs = ox.resample(sig, grid=g, signal="value", statistics="value")
    assert runs.schema.field("value").metadata == {b"unit": b"x"}
    for layout in [g.as_runs(), g.as_zones()]:
        r = ox.resample(sig, grid=layout, signal="value", statistics=["mean", "value"])
        for f in r.schema:
            assert not (f.metadata or {}).keys() & {
                b"composeq:fill",
                b"composeq:fill_oob",
            }, (layout, f.name)


def test_slice_pads_past_the_contig_and_is_ragged():
    sig = signal_table()
    q = pa.table(
        {
            "chrom": ["c1", "c1", "c2", "c1"],
            "start": [-2, 17, 8, 30],
            "end": [2, 22, 14, 34],
            "strand": ["+", "-", "+", "+"],
        }
    )
    pad = ox.slice(sig, q, signal=["value"])
    assert pad.column("value").to_pylist() == [
        [None, None, 1.0, 1.0],
        [3.0, 3.0, 3.0, None, None],
        [None] * 6,
        [None] * 4,
    ]
    assert pa.types.is_large_list(pad.schema.field("value").type), (
        "widths 4, 5, 6, 4 are ragged"
    )
    # The zones are kept as given, none dropped or cut.
    assert pad.column("start").to_pylist() == [-2, 17, 8, 30]
    assert pad.column("end").to_pylist() == [2, 22, 14, 34]
    minus = ox.slice(sig, q.slice(1, 1), signal=["value"], orient="strand")
    assert minus.column("value").to_pylist() == [[None, None, 3.0, 3.0, 3.0]], (
        "padding past the contig's end leads an oriented - row"
    )
    # An in-memory input has no contig list, so a zone on a contig it lacks
    # is an empty zone, and the call warns that no row lies on a
    # zone's contig.
    nope = pa.table({"chrom": ["nope"], "start": [0], "end": [2]})
    with pytest.warns(UserWarning, match="no input row lies on a contig"):
        out = ox.slice(sig, nope, signal=["value"])
    assert out.column("value").to_pylist() == [[None, None]]
    with pytest.raises(ValueError, match="value columns"):
        ox.slice(sig, q)


def test_a_filtered_input_oriented_by_the_zones():
    """Stranded runs, one track per strand: each strand's zones are sliced
    or resampled from that strand's rows, filtered first."""
    runs = pa.table(
        {
            "chrom": ["c1"] * 4,
            "start": [0, 2, 0, 2],
            "end": [2, 4, 2, 4],
            "strand": ["+", "+", "-", "-"],
            "value": [1.0, 2.0, 10.0, 20.0],
        }
    )
    zones = pa.table(
        {"chrom": ["c1", "c1"], "start": [0, 0], "end": [4, 4], "strand": ["+", "-"]}
    )
    with pytest.raises(ValueError, match="not a raster"):
        ox.slice(runs, zones, signal="value")
    got = []
    for strand, row in [("+", 0), ("-", 1)]:
        track = ox.filter(runs, f"strand == '{strand}'")
        zone = zones.slice(row, 1)
        sl = ox.slice(track, zone, signal="value", orient="strand")
        rs = ox.resample(
            track,
            grid=ox.grid(zone, bins=2, orient="strand").as_zones(),
            signal="value",
            statistics="mean",
        )
        got.append(
            (
                sl.column("value").to_pylist()[0],
                rs.column("mean").to_pylist()[0],
                rs.column("reversed").to_pylist()[0],
            )
        )
    assert got == [
        ([1.0, 1.0, 2.0, 2.0], [1.0, 2.0], False),
        ([20.0, 20.0, 10.0, 10.0], [20.0, 10.0], True),
    ]


def test_slices_of_a_bigwig_match_pybigtools(fixtures):
    pybigtools = pytest.importorskip("pybigtools")
    np = pytest.importorskip("numpy")
    bw = ox.BigWigFile(fixtures / "sample.bw")
    ref = pybigtools.open(str(fixtures / "sample.bw"))
    windows = [
        (9_486_500, 9_486_530),
        (10_392_600, 10_392_630),
        (10_971_765, 10_971_795),
        (0, 30),
    ]
    q = pa.table(
        {
            "chrom": ["chr21"] * 4,
            "start": [s for s, _ in windows],
            "end": [e for _, e in windows],
            "strand": ["+", "-", "+", "+"],
        }
    )
    t = ox.slice(bw, q, signal="value", orient="strand")
    assert t.num_rows == 4 and pa.types.is_large_list(t.schema.field("value").type)
    assert t.column_names == ["chrom", "start", "end", "reversed", "value"]
    for row, (s, e), strand in zip(
        t.column("value").to_pylist(), windows, q.column("strand").to_pylist()
    ):
        want = ref.values("chr21", s, e, fillna=math.nan)
        if strand == "-":
            want = want[::-1]
        got = [math.nan if v is None else v for v in row]
        assert np.allclose(got, want, equal_nan=True)
    # The tensor hand-off: NaN written in for null, then (N, L).
    col = t.column("value").combine_chunks()
    assert isinstance(col, pa.LargeListArray)
    arr = np.asarray(col.flatten().fill_null(math.nan)).reshape(4, 30)
    assert arr.shape == (4, 30)
    past = ox.slice(
        bw,
        {"chrom": ["chr21"], "start": [48_129_880], "end": [48_129_910]},
        signal="value",
    )
    assert past.column("value").to_pylist()[0][-15:] == [None] * 15
    assert ox.slice(bw, q.slice(0, 0), signal="value").num_rows == 0


@pytest.mark.parametrize(
    "make, chrom",
    [(lambda fx: ox.FastaFile(fx / "slices.fa"), "chrA")],
    ids=["fasta"],
)
def test_slices_count_zones_per_batch(fixtures, make, chrom):
    """slices() counts zones per batch as zones_per_batch; batch_size counts
    the rows of a read everywhere else (contract section 4)."""
    f = make(fixtures)
    zones = {
        "chrom": [chrom] * 7,
        "start": list(range(7)),
        "end": [s + 3 for s in range(7)],
    }
    batches = list(f.slices(zones, zones_per_batch=3))
    assert [b.num_rows for b in batches] == [3, 3, 1]
    with pytest.raises(TypeError, match="batch_size"):
        f.slices(zones, batch_size=3)
    with pytest.raises(ValueError, match="zones_per_batch") as e:
        f.slices(zones, zones_per_batch=0)
    assert "batch_size" not in str(e.value)
    with pytest.raises(TypeError, match="zones_per_batch"):
        f.slices(zones, zones_per_batch=1.5)


@pytest.mark.parametrize(
    "make, chrom",
    [(lambda fx: ox.FastaFile(fx / "slices.fa"), "chrA")],
    ids=["fasta"],
)
def test_slices_refuse_a_zone_table_without_a_coordinate(fixtures, make, chrom):
    # A missing column is a ValueError, not a KeyError.
    f = make(fixtures)
    zones = {"chrom": [chrom], "start": [0], "end": [5]}
    for name in zones:
        part = {k: v for k, v in zones.items() if k != name}
        empty = pa.table(part).slice(0, 0)
        for rows in [part, empty]:
            with pytest.raises(ValueError, match=f"zone table has no.*{name}"):
                f.slices(rows).read_all()


@pytest.mark.parametrize(
    "make, chrom",
    [(lambda fx: ox.FastaFile(fx / "slices.fa"), "chrA")],
    ids=["fasta"],
)
@pytest.mark.parametrize("name", ["start", "end"])
def test_slices_refuse_a_null_coordinate(fixtures, make, chrom, name):
    # The kernel's ValueError, not a TypeError from max() or min().
    # The null zone is in the second group, and is numbered in the whole
    # table.
    f = make(fixtures)
    zones = {"chrom": [chrom, chrom], "start": [0, 2], "end": [5, 9]}
    zones[name] = pa.array([zones[name][0], None], pa.int64())
    with pytest.raises(ValueError, match=f"^zone 1: {name} is null"):
        f.slices(zones, zones_per_batch=1).read_all()


_FAULTS = {
    "unknown contig": (("nope", 0, 4), "zone 4: unknown contig"),
    "null start": ((None, None, 4), "zone 4: start is null"),
    "reversed": ((None, 5, 4), "zone 4: end 4 is before start 5"),
}


@pytest.mark.parametrize(
    "make, chrom",
    [(lambda fx: ox.FastaFile(fx / "slices.fa"), "chrA")],
    ids=["fasta"],
)
@pytest.mark.parametrize("fault", list(_FAULTS))
def test_slices_raise_zone_errors_at_the_call(fixtures, make, chrom, fault):
    """A fault in a later group is raised at the slices() call,
    before any row is read, and names the zone's row in the whole table."""
    (c, s, e), message = _FAULTS[fault]
    f = make(fixtures)
    zones = {
        "chrom": [chrom] * 4 + [c or chrom],
        "start": pa.array([0, 1, 2, 3, s], pa.int64()),
        "end": [4, 5, 6, 7, e],
    }
    with pytest.raises(ValueError, match=f"^{message}"):
        f.slices(zones, zones_per_batch=2)


def test_a_reader_is_read_in_groups_over_their_regions(fixtures, monkeypatch):
    """A reader with an index is read once per group of zones, over the
    group's regions, and the groups' outputs in order are the result in
    zone order. A zone past either end of its contig is kept, with nulls
    there."""
    bw = ox.BigWigFile(fixtures / "sample.bw")
    zones = {
        "chrom": ["chr21"] * 5,
        "start": [9_486_500, 10_392_610, 10_971_760, -5, 48_129_890],
        "end": [9_486_530, 10_392_625, 10_971_780, 10, 48_129_900],
    }
    whole = ox.slice(bw.read(), zones, signal="value")
    reads = []
    real = ox.BigWigFile.with_regions

    def spy(self, regions):
        reads.append(regions)
        return real(self, regions)

    monkeypatch.setattr(ox.BigWigFile, "with_regions", spy)
    monkeypatch.setattr(ox.kernel, "_ZONES_PER_GROUP", 2)
    parts = ox.slice(bw, zones, signal="value", stream=True)
    batches = list(parts)
    assert [b.num_rows for b in batches] == [2, 2, 1]
    assert pa.Table.from_batches(batches).equals(whole)
    assert (
        pa.Table.from_batches(batches).column("value").to_pylist()[3][:5] == [None] * 5
    )
    # One read per group, over that group's zones only, from 0.
    assert [r.to_arrow().to_pylist() for r in reads] == [
        [
            {"chrom": "chr21", "start": 9_486_500, "end": 9_486_530},
            {"chrom": "chr21", "start": 10_392_610, "end": 10_392_625},
        ],
        [
            {"chrom": "chr21", "start": 0, "end": 10},
            {"chrom": "chr21", "start": 10_971_760, "end": 10_971_780},
        ],
        [{"chrom": "chr21", "start": 48_129_890, "end": 48_129_900}],
    ]


def test_a_one_based_reader_is_refused(fixtures):
    """A reader opened with coords="11" gives 1-based starts, which the
    kernel refuses: positions must be canonical."""
    zones = {"chrom": ["chr21"], "start": [9_486_500], "end": [9_486_530]}
    one_based = ox.BigWigFile(fixtures / "sample.bw", coords="11")
    with pytest.raises(ValueError, match="labeled 1-based"):
        ox.slice(one_based, zones, signal="value")
