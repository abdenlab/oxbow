"""The kernel functions over a BAM region, checked against pysam."""

import warnings

import pyarrow as pa
import pysam
import pytest
from _arrow import pylist

import oxbow as ox

REGION = ("chr1", 10_000, 11_000)


@pytest.fixture(scope="module")
def bam(fixtures):
    return ox.BamFile(fixtures / "sample.bam")


@pytest.fixture(scope="module")
def reads(fixtures):
    with pysam.AlignmentFile(str(fixtures / "sample.bam")) as f:
        return [r for r in f.fetch(*REGION)]


def test_events_span_depth(bam, reads):
    t = bam.with_regions(REGION).read()
    members = ox.events(t, position="span", spliced=True, stranded=False)
    assert members.column_names == ["chrom", "start", "end"]
    runs = ox.rasterize(
        members,
        grid=ox.disjoin(members, contigs=bam.contigs),
        aggregates=["count"],
    )
    # The gaps between the reads are bins of count 0.
    assert 0 in runs.column("count").to_pylist()
    covered = sum((r["end"] - r["start"]) * r["count"] for r in runs.to_pylist())
    want = sum(
        length
        for r in reads
        if not r.is_unmapped
        for op, length in r.cigartuples
        if op in (0, 2, 7, 8)
    )
    assert covered == want


def test_rasterize_over_a_zone_and_the_contigs(bam):
    t = bam.with_regions(REGION).read()
    zones = {"chrom": ["chr1"], "start": [10_000], "end": [11_000]}
    g = ox.grid(zones, bin_size=100)
    cells = ox.rasterize(t, grid=g, aggregates=["count"])
    assert cells.num_rows == 10
    # Run form has no zone_id unless asked.
    assert cells.column_names == ["chrom", "start", "end", "count"]
    assert cells.column("start").to_pylist() == list(range(10_000, 11_000, 100))
    assert sum(pylist(cells.column("count"))) >= t.num_rows
    keyed = ox.rasterize(t, grid=g.with_zone_id(), aggregates=["count"])
    assert keyed.column_names[0] == "zone_id"
    # Over the contigs, the bins with reads, by a filter on the count.
    sparse = ox.filter(
        ox.rasterize(
            t, grid=ox.grid(contigs=bam.contigs, bin_size=100), aggregates=["count"]
        ),
        "count > 0",
    )
    assert 0 < sparse.num_rows <= cells.num_rows
    assert not sparse.schema.field("count").metadata
    # Depth as the disjoin, then mean depth per bin as zone form.
    depth = ox.filter(
        ox.rasterize(t, grid=ox.disjoin(t, contigs=bam.contigs), aggregates=["count"]),
        "count > 0",
    )
    dense = ox.resample(
        depth, grid=g.as_zones(), signal=["count"], statistics=["mean0"]
    )
    assert dense.num_rows == 1 and len(dense.column("mean0")[0]) == 10


def test_requests_name_their_columns(bam):
    t = bam.with_regions(REGION).read()
    g = ox.grid(contigs=bam.contigs, bin_size=100)
    with pytest.raises(ValueError, match=r"^aggregates\[0\]: sum needs a column"):
        ox.rasterize(t, grid=g, aggregates=["sum"])
    with pytest.raises(ValueError, match="value columns"):
        ox.resample(t, grid=g, statistics=["mean"])
    chr2 = ox.grid(contigs=[("chr2", 1000)], bin_size=1000)
    with pytest.warns(
        UserWarning, match=f"{t.num_rows} lie on a contig not in the grid's contigs"
    ):
        ox.rasterize(t, grid=chr2, aggregates=["count"])


def test_filter_expression(bam, reads):
    t = bam.with_regions(REGION).read()
    kept = ox.filter(t, "mapping_quality >= 30")
    assert kept.num_rows == sum(r.mapping_quality >= 30 for r in reads)
    assert ox.filter(bam.with_regions(REGION).scan(), "mapping_quality >= 30") == kept


def test_with_column_then_sum(bam):
    t = bam.with_regions(REGION).read()
    weighted = ox.with_column(t, "w", "mapping_quality * 2")
    assert weighted.column("w").to_pylist() == [
        2 * q for q in t.column("mapping_quality").to_pylist()
    ]
    cells = ox.rasterize(
        weighted,
        grid=ox.grid({"chrom": ["chr1"], "start": [10_000], "end": [11_000]}, bins=1),
        aggregates=[("sum", "w")],
    )
    assert cells.column("sum").to_pylist() == [float(sum(pylist(weighted.column("w"))))]


def test_with_column_replaces_a_column_of_its_name(bam):
    # In place, as float64, read from the old values.
    t = bam.with_regions(REGION).read()
    out = ox.with_column(t, "mapping_quality", "mapping_quality * 2")
    assert out.column_names == t.column_names
    assert out.schema.field("mapping_quality").type == pa.float64()
    assert out.column("mapping_quality").to_pylist() == [
        None if q is None else 2.0 * q for q in t.column("mapping_quality").to_pylist()
    ]
    out = ox.with_column(t, "start", "start + 1")
    assert out.column_names == t.column_names
    assert out.column_names.index("start") == t.column_names.index("start")
    assert out.column("start").to_pylist() == [
        float(s + 1) for s in t.column("start").to_pylist()
    ]


def test_events_weight_ignores_an_input_column_named_weight():
    # The weight is computed, not read from an input `__weight`.
    t = pa.table(
        {
            "chrom": ["c1"],
            "start": [0],
            "end": [5],
            "__weight": [7.0],
            "w": [2.0],
        }
    )
    out = ox.events(t, position="span", weight="w")
    assert out.column("weight").to_pylist() == [2.0]


def test_events_midpoint_needs_template_length():
    # An error at the call, not an empty table.
    t = pa.table({"chrom": ["c1"], "start": [0], "end": [5], "v": [1.0]})
    with pytest.raises(ValueError, match='no column "template_length"'):
        ox.events(t, position="midpoint")
    with pytest.raises(ValueError, match="template_length"):
        ox.events(t.slice(0, 0), position="midpoint")
    pair = t.append_column("template_length", pa.array([10], pa.int32()))
    assert ox.events(pair, position="midpoint").num_rows == 1


def test_unknown_contig_lengths(fixtures):
    """A tabix index stores no lengths: `contigs` says None, not 0. A grid on
    whole contigs needs the length; a zone table does not."""
    bed = ox.BedFile(fixtures / "sample.bed.gz")
    assert all(length is None for _, length in bed.contigs)
    t = bed.with_regions("chr1").read()
    with pytest.raises(ValueError, match="no known length"):
        ox.grid(contigs=bed.contigs, bin_size=10**6)
    zones = pa.table({"chrom": ["chr1"], "start": [0], "end": [3 * 10**8]})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = ox.rasterize(t, grid=ox.grid(zones, bins=1), aggregates=["count"])
    assert out.column("count").to_pylist() == [t.num_rows]


def test_null_locus_rows_are_counted_and_warned():
    t = pa.table(
        {"chrom": ["c", None, "c"], "start": [0, 0, None], "end": [10, 10, 10]}
    )
    g = ox.grid(contigs=[("c", 10)], bins=1)
    with pytest.warns(UserWarning) as w:
        out = ox.rasterize(t, grid=g, aggregates=["count"])
    assert [str(x.message) for x in w] == [
        "input rows: 2 have a null chrom, start or end and were dropped"
    ]
    assert out["count"].to_pylist() == [1]


# No out-of-bounds policy, contigs from the zones, the removed
# options, and resample_summaries.

PAST = pa.table(
    {
        "chrom": ["c", "c", "c"],
        "start": [-20, 80, 200],
        "end": [20, 120, 240],
    }
)


def test_zones_past_the_contig_are_laid_as_given():
    """Zones overhanging the start, the end, and wholly
    outside; a bin outside its contig is an empty bin."""
    runs = pa.table({"chrom": ["c"], "start": [0], "end": [100], "value": [5.0]})
    g = ox.grid(PAST, bins=4).as_zones()
    out = ox.resample(
        runs,
        grid=g,
        signal="value",
        statistics=["bases_covered", "mean", "mean0", "coverage_frac"],
    )
    assert out.column("start").to_pylist() == [-20, 80, 200]
    assert out.column("end").to_pylist() == [20, 120, 240]
    assert out.column("bases_covered").to_pylist() == [
        [0, 0, 10, 10],
        [10, 10, 0, 0],
        [0] * 4,
    ]
    assert out.column("mean").to_pylist() == [
        [None, None, 5.0, 5.0],
        [5.0, 5.0, None, None],
        [None] * 4,
    ]
    assert out.column("mean0").to_pylist()[1] == [5.0, 5.0, 0.0, 0.0]
    assert out.column("coverage_frac").to_pylist()[2] == [0.0] * 4
    assert pa.types.is_fixed_size_list(out.schema.field("mean").type)
    members = pa.table({"chrom": ["c"], "start": [90], "end": [100], "w": [2.0]})
    counts = ox.rasterize(members, grid=g, aggregates=["count", ("sum", "w")])
    assert counts.column("count").to_pylist() == [[0] * 4, [0, 1, 0, 0], [0] * 4]
    assert counts.column("sum").to_pylist()[2] == [0.0] * 4


def test_a_bin_across_the_contig_end_divides_by_its_width():
    runs = pa.table({"chrom": ["c"], "start": [0], "end": [25], "value": [2.0]})
    out = ox.resample(
        runs,
        grid=ox.grid({"chrom": ["c"], "start": [0], "end": [30]}, bin_size=10),
        signal="value",
        statistics=["coverage_frac", "mean0", "mean"],
    )
    assert out.column("coverage_frac").to_pylist() == [1.0, 1.0, 0.5]
    assert out.column("mean0").to_pylist() == [2.0, 2.0, 1.0]
    assert out.column("mean").to_pylist() == [2.0] * 3


def test_contigs_come_from_the_zones():
    """A zone grid takes no contigs. chrom's dictionary is the zones'
    contigs, and rows on other contigs are dropped uncounted."""
    members = pa.table(
        {"chrom": ["d", "c", "c"], "start": [0, 1, 5], "end": [4, 3, 50]}
    )
    zones = {"chrom": ["c", "c"], "start": [0, 40], "end": [10, 60]}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        g = ox.grid(zones, bins=2)
        out = ox.rasterize(members, grid=g, aggregates="count")
    assert out.column("count").to_pylist() == [1, 1, 1, 0]
    chrom = out.column("chrom").combine_chunks()
    assert isinstance(chrom, pa.DictionaryArray)
    assert chrom.dictionary.to_pylist() == ["c"]
    # Without zones, contigs is needed.
    with pytest.raises(ValueError, match="needs contigs"):
        ox.grid(bins=2)  # pyright: ignore[reportCallIssue] -- wrong on purpose


def test_zone_id_only_under_with_zone_id():
    members = pa.table({"chrom": ["c"], "start": [0], "end": [4]})
    g = ox.grid({"chrom": ["c"], "start": [0], "end": [4]}, bins=2)
    runs = ox.rasterize(members, grid=g, aggregates="count")
    assert runs.column_names == ["chrom", "start", "end", "count"]
    zf = ox.rasterize(members, grid=g.as_zones(), aggregates="count")
    assert zf.column_names == ["chrom", "start", "end", "count"]
    zf = ox.rasterize(members, grid=g.as_zones().with_zone_id(), aggregates="count")
    assert zf.column_names == ["zone_id", "chrom", "start", "end", "count"]


SIGNAL = {"chrom": ["c"], "start": [0], "end": [4], "value": [1.0], "v2": [2.0]}
ZONES = {"chrom": ["c"], "start": [0], "end": [4], "strand": ["+"]}
_CONTIGS = [("c", 10)]
_ONE = ox.grid(contigs=_CONTIGS, bins=1)


def _summaries():
    return pa.table(
        {
            "chrom": ["c"],
            "start": [0],
            "end": [10],
            "bases_covered": [10],
            "nan_count": pa.array([None], pa.int64()),
            "min": [1.0],
            "max": [1.0],
            "sum": [10.0],
            "sum_squares": [10.0],
        }
    )


# These are on the grid now.
_GRID_KEYS = ["zones", "layout", "orient", "contigs"]

_REMOVED = {
    "rasterize": (
        lambda **kw: ox.rasterize(SIGNAL, grid=_ONE, aggregates="count", **kw),
        ["oob", "group_by", "empty", "strand_group", "length", "echo", *_GRID_KEYS],
    ),
    "resample": (
        lambda **kw: ox.resample(
            SIGNAL, grid=_ONE, signal="value", statistics="mean", **kw
        ),
        [
            "oob",
            "group_by",
            "empty",
            "strand_group",
            "strand_pairs",
            "length",
            "echo",
            "input_layout",
            *_GRID_KEYS,
        ],
    ),
    "resample_summaries": (
        lambda **kw: ox.resample_summaries(
            _summaries(), grid=_ONE, statistics="mean", **kw
        ),
        ["oob", "empty", *_GRID_KEYS],
    ),
    "slice": (
        lambda **kw: ox.slice(SIGNAL, ZONES, signal="value", **kw),
        [
            "oob",
            "group_by",
            "strand_group",
            "strand_pairs",
            "length",
            "echo",
            "first_row",
            "contigs",
        ],
    ),
}


@pytest.mark.parametrize(
    "func, option",
    [(f, o) for f, (_, options) in _REMOVED.items() for o in options],
)
def test_removed_options_are_refused(func, option):
    call, _ = _REMOVED[func]
    call()  # the call works without the option
    with pytest.raises(TypeError, match=option):
        call(**{option: None})


@pytest.mark.parametrize("option", ["oob", "echo", "length"])
def test_removed_slices_options_are_refused(fixtures, option):
    fa = ox.FastaFile(fixtures / "slices.fa")
    with pytest.raises(TypeError, match=option):
        fa.slices({"chrom": ["chrA"], "start": [0], "end": [3]}, **{option: None})
    with pytest.raises(TypeError, match="oob"):
        fa.sequence(("chrA", 0, 3), oob="pad")  # pyright: ignore[reportCallIssue] -- wrong on purpose


def test_merge_summaries_is_renamed():
    assert not hasattr(ox, "merge_summaries")
    assert not hasattr(ox.kernel, "merge_summaries")
    assert "resample_summaries" in ox.__all__


def test_resample_summaries_splits_by_default():
    """Without exact, a record that crosses a bin edge is split; with
    exact=True, it is the misaligned error."""
    kw = {"grid": ox.grid(contigs=_CONTIGS, bin_size=4), "statistics": "sum"}
    out = ox.resample_summaries(_summaries(), **kw)
    assert out.column("sum").to_pylist() == pytest.approx([4.0, 4.0, 2.0])
    with pytest.raises(ValueError, match="^misaligned"):
        ox.resample_summaries(_summaries(), exact=True, **kw)


def test_several_aggregates_and_value_columns():
    members = pa.table(
        {
            "chrom": ["c", "c"],
            "start": [0, 2],
            "end": [4, 6],
            "a": [1.0, 2.0],
            "b": [3.0, 4.0],
        }
    )
    out = ox.rasterize(
        members,
        grid=_ONE,
        aggregates=[
            {"name": "sum", "column": "a", "as": "x"},
            {"name": "sum", "column": "b", "as": "y"},
        ],
    )
    assert out.select(["x", "y"]).to_pylist() == [{"x": 3.0, "y": 7.0}]
    two = ox.resample(
        SIGNAL,
        grid=ox.grid(ZONES, bins=2),
        signal=["value", "v2"],
        statistics=["mean", "max"],
    )
    assert two.column_names == ["chrom", "start", "end", "value", "v2"]
    assert two.column("v2").to_pylist() == [{"mean": 2.0, "max": 2.0}] * 2


def test_an_overlap_is_an_error_only_inside_a_zone():
    """Two rows that share a base outside every zone are accepted;
    inside a zone they are an error."""
    zones = {"chrom": ["c"], "start": [0], "end": [20]}
    g = ox.grid(zones, bin_size=5)
    outside = {
        "chrom": ["c"] * 3,
        "start": [0, 45, 50],
        "end": [10, 60, 70],
        "value": [1.0, 2.0, 3.0],
    }
    out = ox.resample(outside, grid=g, signal="value", statistics="mean")
    assert out.column("mean").to_pylist() == [1.0, 1.0, None, None]
    inside = {
        "chrom": ["c"] * 2,
        "start": [0, 15],
        "end": [18, 30],
        "value": [1.0, 2.0],
    }
    with pytest.raises(ValueError, match="rows 0 and 1 overlap on c"):
        ox.resample(inside, grid=g, signal="value", statistics="mean")
