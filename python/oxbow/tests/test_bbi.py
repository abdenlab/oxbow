"""BigWigFile, BigBedFile and BbiZoom against pybigtools on the fixtures."""

import math
import pickle

import pyarrow as pa
import pyarrow.compute as pc
import pytest
from _arrow import assert_same_rows

import oxbow as ox

pybigtools = pytest.importorskip("pybigtools")


def test_bigwig_intervals_match(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    assert bw.kind == "bigwig"
    assert bw.contigs == [("chr21", 48_129_895)]
    ref = pybigtools.open(str(fixtures / "sample.bw"))
    want = list(ref.records("chr21", 9_000_000, 11_000_000))
    t = bw.with_regions(("chr21", 9_000_000, 11_000_000)).read()
    assert [(r["start"], r["end"], r["value"]) for r in t.to_pylist()] == want
    assert (
        bw.with_regions("chr21").read().num_rows
        == len(list(ref.records("chr21", 0, 48_129_895)))
        == 100
    )
    assert bw.zoom_levels == ref.zooms()


def test_bigwig_header_and_zoom(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    h = bw.metadata()["header"]
    assert h["version"] == 4 and h["zoom_levels"][0]["reduction"] == bw.zoom_levels[0]
    total = h["total_summary"]
    assert total["bases_covered"] == 705 and total["sum"] == 30_900.0
    assert h["auto_sql"] is None
    z = bw.zoom(0)
    assert (
        isinstance(z, ox.BbiZoom)
        and z.level == 0
        and bw.zoom_levels[z.level] == h["zoom_levels"][0]["reduction"]
    )
    # The whole level against pybigtools, field by field.
    ref = pybigtools.open(str(fixtures / "sample.bw"))
    want = [
        {
            "chrom": "chr21",
            "start": s,
            "end": e,
            "bases_covered": d["bases_covered"],
            # A version 4 zoom record has no NaN count.
            "nan_count": None,
            "min": d["min_val"],
            "max": d["max_val"],
            "sum": d["sum"],
            "sum_squares": d["sum_squares"],
        }
        for s, e, d in ref.zoom_records(bw.zoom_levels[0], "chr21")
    ]
    assert z.with_regions("chr21").read().to_pylist() == want
    assert bw.zoom(1).with_regions("chr21").read(
        columns=["start", "sum"]
    ).column_names == [
        "start",
        "sum",
    ]
    assert bw.level_for(bw.zoom_levels[1] * 3) == 1
    assert bw.level_for(bw.zoom_levels[2] * 2) == 2
    assert bw.level_for(1000) is None
    with pytest.raises(IndexError):
        bw.zoom(99)


def _cells(size: int, n: int) -> pa.Table:
    """A summary table of `n` cells of `size` bases from 0 on chr21, each
    with a value of 1 at every base."""
    starts = [k * size for k in range(n)]
    return pa.table(
        {
            "chrom": ["chr21"] * n,
            "start": starts,
            "end": [s + size for s in starts],
            "bases_covered": [size] * n,
            "nan_count": [0] * n,
            "min": [1.0] * n,
            "max": [1.0] * n,
            "sum": [float(size)] * n,
            "sum_squares": [float(size)] * n,
        }
    )


def test_level_for_is_the_core_rule(fixtures):
    # The level is the coarsest whose reduction is at most
    # bin_size / min_records_per_bin, inclusive.
    bw = ox.BigWigFile(fixtures / "sample.bw")
    r0, r1, r2 = bw.zoom_levels
    assert bw.level_for(2 * r0) == 0
    assert bw.level_for(2 * r0 - 1) is None
    assert bw.level_for(2 * r1 - 1) == 0
    assert bw.level_for(2 * r1) == 1
    assert bw.level_for(1e15) == 2
    # The size need not be whole: a bins grid gives a zone's width over n.
    assert bw.level_for(2 * r0 + 0.5) == 0
    assert bw.level_for(r1, min_records_per_bin=1) == 1
    assert bw.level_for(r1 - 1, min_records_per_bin=1) == 0
    assert bw.level_for(r2, min_records_per_bin=0.5) == 2
    assert bw.level_for(r2 / 2 - 1, min_records_per_bin=0.5) == 1
    assert bw.level_for(8 * r0, min_records_per_bin=4) == 0
    # A size that is not a positive finite number gives None, an int too
    # large for a float included.
    for bad in (0, -r0, -1.5, math.nan, math.inf, -math.inf, 10**400, -(10**400)):
        assert bw.level_for(bad) is None
    for bad in ("1000", b"1000", True, None, [1000]):
        with pytest.raises(TypeError, match="bin_size must be a number"):
            bw.level_for(bad)  # pyright: ignore[reportArgumentType] -- tested
    for bad in (0, -1, math.nan, math.inf):
        with pytest.raises(ValueError, match="min_records_per_bin"):
            bw.level_for(2 * r0, min_records_per_bin=bad)
        with pytest.raises(ValueError, match="min_records_per_bin"):
            bw.level_for(0, min_records_per_bin=bad)
    with pytest.raises(TypeError, match="min_records_per_bin must be a number"):
        bw.level_for(2 * r0, min_records_per_bin="2")  # pyright: ignore[reportArgumentType] -- tested
    # There is no zones or statistics keyword.
    with pytest.raises(TypeError):
        bw.level_for(2 * r0, zones={"chrom": [], "start": [], "end": []})  # pyright: ignore[reportCallIssue] -- tested
    with pytest.raises(TypeError):
        bw.level_for(2 * r0, statistics="mean")  # pyright: ignore[reportCallIssue] -- tested
    # A bigBed's levels summarize the depth of its features; the rule is
    # the same.
    bb = ox.BigBedFile(fixtures / "sample.bb")
    assert bb.level_for(2 * bb.zoom_levels[0]) == 0
    assert bb.level_for(2 * bb.zoom_levels[1]) == 1
    assert bb.level_for(bb.zoom_levels[0]) is None


def test_resample_summaries_weights_split_records():
    # One record [0, 10) with 5 bases covered, a sum of 15 (a mean of 3),
    # a min of 1 and a max of 5, on a grid of 3-base bins.
    t = pa.table(
        {
            "chrom": ["chr21"],
            "start": [0],
            "end": [10],
            "bases_covered": [5],
            "nan_count": [None],
            "min": [1.0],
            "max": [5.0],
            "sum": [15.0],
            "sum_squares": [55.0],
        },
        schema=pa.schema(
            [
                ("chrom", pa.string()),
                ("start", pa.int64()),
                ("end", pa.int64()),
                ("bases_covered", pa.int64()),
                ("nan_count", pa.int64()),
                ("min", pa.float64()),
                ("max", pa.float64()),
                ("sum", pa.float64()),
                ("sum_squares", pa.float64()),
            ]
        ),
    )
    stats = ["bases_covered", "sum", "sum_squares", "min", "max", "mean", "std"]
    kw = {"grid": ox.grid(contigs=[("chr21", 12)], bin_size=3), "statistics": stats}
    # The weighted merge is the default, and exact=True refuses.
    with pytest.raises(ValueError, match="^misaligned"):
        ox.resample_summaries(t, **kw, exact=True)
    out = ox.resample_summaries(t, **kw).to_pylist()
    assert ox.resample_summaries(t, **kw, exact=False).to_pylist() == out
    # Bins [0, 3), [3, 6) and [6, 9) take 0.3 of the record, a weighted
    # count of 1.5, rounded up to 2 with the sums scaled by 2 / 1.5. The bin
    # [9, 12) takes 0.1: a count of 0.5, rounded up to 1.
    assert [r["bases_covered"] for r in out] == [2, 2, 2, 1]
    assert [r["sum"] for r in out] == pytest.approx([6.0, 6.0, 6.0, 3.0])
    assert [r["sum_squares"] for r in out] == pytest.approx([22.0, 22.0, 22.0, 11.0])
    assert [(r["min"], r["max"]) for r in out] == [(1.0, 5.0)] * 4
    # The rescale keeps the mean and the std of the weighted values.
    assert [r["mean"] for r in out] == pytest.approx([3.0] * 4)
    assert [r["std"] for r in out] == pytest.approx([math.sqrt(11 - 9)] * 4)

    # Records that lie inside the bins give the exact merge.
    cells = _cells(10, 6)
    aligned = {
        "grid": ox.grid(contigs=[("chr21", 60)], bin_size=20),
        "statistics": stats,
    }
    assert ox.resample_summaries(cells, **aligned).equals(
        ox.resample_summaries(cells, **aligned, exact=True)
    )


def test_level_for_merges_on_a_misaligned_grid(fixtures):
    # The fixture's zoom records start where its data starts, on no level's
    # grid, so the exact merge refuses the level that level_for names. The
    # default weighted merge takes it, and its means are close to those of
    # the base data.
    bw = ox.BigWigFile(fixtures / "sample.bw")
    g = ox.grid(contigs=bw.contigs, bin_size=6_000_000)
    b = g.bin_size
    level = bw.level_for(b)
    assert level == 0
    summ = bw.zoom(level).read()
    stats = ["mean", "min", "max", "bases_covered"]
    with pytest.raises(ValueError, match="^misaligned"):
        ox.resample_summaries(summ, grid=g, statistics=stats, exact=True)
    t = ox.resample_summaries(summ, grid=g, statistics=stats)
    base = ox.resample(bw.read(), signal="value", grid=g, statistics=stats)
    assert t.num_rows == base.num_rows == -(-bw.contigs[0][1] // b)
    assert t.select(["chrom", "start", "end"]).equals(
        base.select(["chrom", "start", "end"])
    )
    compared = 0
    for got, want in zip(t.to_pylist(), base.to_pylist()):
        if got["mean"] is not None:
            assert got["min"] <= got["mean"] <= got["max"]
        if want["mean"] is not None:
            # The fixture's records are 2.6 Mb wide with 25 to 65 bases
            # covered, so the weighted means differ from the base data's
            # by up to a few percent.
            assert got["mean"] == pytest.approx(want["mean"], rel=0.05)
            compared += 1
    assert compared >= 6
    # The total count is at least the level's, and at most one more per bin.
    total = pc.sum(summ.column("bases_covered")).as_py()
    got_total = pc.sum(t.column("bases_covered")).as_py()
    assert total <= got_total <= total + t.num_rows


def test_bigbed_entries_match(fixtures):
    bb = ox.BigBedFile(fixtures / "sample.bb")
    assert bb.kind == "bigbed"
    assert bb.metadata()["header"]["auto_sql"].startswith("table bed")
    ref = pybigtools.open(str(fixtures / "sample.bb"))
    want = [(s, e) for s, e, *_ in ref.records("chr21", 0, 48_129_895)]
    t = bb.with_regions("chr21").read()
    assert [(r["start"], r["end"]) for r in t.to_pylist()] == want
    assert t.num_rows == 100
    plus = ox.BigBedFile(fixtures / "sample.bb", bed_schema="bed3+")
    assert plus.columns == ["chrom", "start", "end", "rest"]
    assert plus.with_regions("chr21").read().column("rest").to_pylist()[0] == ""


def test_wrong_class(fixtures):
    with pytest.raises(ValueError):
        ox.BigWigFile(fixtures / "sample.bb")
    with pytest.raises(ValueError):
        ox.BigBedFile(fixtures / "sample.bw")


def test_zoom_mean_with_uncounted_nan(fixtures):
    """A zoom level's nan_count is null, and the kernel takes
    it as 0, so mean is sum / bases_covered rather than null."""
    bw = ox.BigWigFile(fixtures / "sample.bw")
    z = bw.zoom(0).with_regions("chr21").read()
    assert z.column("nan_count").null_count == z.num_rows
    t = ox.resample_summaries(
        z,
        grid=ox.disjoin(z, contigs=bw.contigs),
        statistics=["mean", "sum", "bases_covered"],
    )
    rows = [r for r in t.to_pylist() if r["chrom"] == "chr21" and r["bases_covered"]]
    assert rows and all(r["mean"] == r["sum"] / r["bases_covered"] for r in rows)


def _as_text(v):
    """A typed value as the bigBed text that holds it."""
    if isinstance(v, list):
        return "".join(f"{x}," for x in v)
    return str(v)


@pytest.mark.parametrize("name, defined", [("bigChain.bb", 6), ("bigPsl.bb", 12)])
def test_autosql_types_match_pybigtools(fixtures, name, defined):
    """UCSC example bigBeds, their fields past the standard
    ones typed from the autoSql, read the same values pybigtools reads as
    text."""
    pybigtools = pytest.importorskip("pybigtools")
    bb = ox.BigBedFile(fixtures / name)
    ref = pybigtools.open(str(fixtures / name))
    attrs = bb.schema.names[3 + (defined - 3 - (1 if defined >= 10 else 0)) :]
    attrs = [a for a in attrs if a != "rest"]
    for chrom, _ in bb.contigs:
        rows = bb.with_regions(chrom).read().to_pylist()
        want = list(ref.records(chrom))
        assert len(rows) == len(want) > 0
        for row, rec in zip(rows, want):
            fields = rec[2:][defined - 3 :]
            assert [_as_text(row[a]) for a in attrs] == list(fields)
            assert row["rest"] == ""


def test_typed_attributes_of_ucsc_examples(fixtures):
    psl = ox.BigBedFile(fixtures / "bigPsl.bb").schema
    assert str(psl.field("oChromStart").type) == "uint32"
    assert str(psl.field("oChromStarts").type) == "list<item: int32 not null>"
    assert str(psl.field("oSequence").type) == "large_string"
    assert str(psl.field("oStrand").type) == "string"
    chain = ox.BigBedFile(fixtures / "bigChain.bb").schema
    assert chain.names[6:] == [
        "tSize",
        "qName",
        "qSize",
        "qStart",
        "qEnd",
        "chainScore",
        "rest",
    ]


def test_chromosome_tree_after_the_data(tmp_path):
    """pybigtools writes the chromosome tree after the data section; the
    header's offset finds it there."""
    pybigtools = pytest.importorskip("pybigtools")
    path = tmp_path / "late-tree.bb"
    pybigtools.open(str(path), "w").write(
        {"c1": 1000}, [("c1", 10, 20, "a\t1"), ("c1", 30, 40, "b\t2")]
    )
    bb = ox.BigBedFile(path)
    assert bb.contigs == [("c1", 1000)]
    assert [
        (r["start"], r["rest"]) for r in bb.with_regions("c1").read().to_pylist()
    ] == [
        (10, "a\t1"),
        (30, "b\t2"),
    ]


@pytest.mark.parametrize("known_size", [True, False])
def test_whole_file_scan_over_many_contigs(tmp_path, known_size):
    """A read with no region gives every record in file order, in a few
    round trips however many contigs the file has. A small window spreads
    the data blocks over many steps, and the zoom level's data ends near
    the end of the file, so that requests rounded up to the block size run
    past it, whether or not the source knows the file's size."""
    import oxbow.io as oxio

    path = tmp_path / "many.bw"
    contigs = {f"c{i}": 100_000 for i in range(40)}
    want = [
        (c, s, s + 5, float(i))
        for i, c in enumerate(contigs)
        for s in range(0, 50_000, 25)
    ]
    pybigtools.open(str(path), "w").write(contigs, iter(want))
    data = path.read_bytes()
    calls = []

    def read(start, end):
        calls.append((start, end))
        return data[start:end]

    size = len(data) if known_size else None
    bw = ox.BigWigFile(oxio.RangeFunction(read, size=size, window=16 << 10))
    t = bw.read()
    assert [
        (r["chrom"], r["start"], r["end"], r["value"]) for r in t.to_pylist()
    ] == want
    whole = len(calls)
    calls.clear()
    assert sum(bw.with_regions(c).read().num_rows for c, _ in bw.contigs) == len(want)
    assert whole < len(calls)
    zoom = bw.zoom(0)
    assert zoom.read().num_rows == sum(
        zoom.with_regions(c).read().num_rows for c, _ in bw.contigs
    )


@pytest.mark.parametrize(
    "cls, name",
    [
        (ox.BigWigFile, "sample.bw"),
        (ox.BigBedFile, "sample.bb"),
        (ox.BigBedFile, "bigPsl.bb"),
    ],
)
def test_zoom_record_counts_match_rows(fixtures, cls, name):
    f = cls(fixtures / name)
    assert f.zoom_levels == pybigtools.open(str(fixtures / name)).zooms()
    counts = [z["record_count"] for z in f.metadata()["header"]["zoom_levels"]]
    assert len(counts) == len(f.zoom_levels)
    for k, count in enumerate(counts):
        z = f.zoom(k)
        assert count == sum(
            z.with_regions(chrom).read().num_rows for chrom, _ in f.contigs
        )
        assert z.metadata()["header"]["zoom_levels"][k]["record_count"] == count


def test_a_zoom_level_is_a_whole_data_source(fixtures):
    """A zoom level pickles, through its file's snapshot, and converts like
    any data source."""
    import pickle

    z = ox.BigWigFile(fixtures / "sample.bw").zoom(1)
    assert isinstance(z, ox.DataSource) and z.level == 1
    copy = pickle.loads(pickle.dumps(z))
    assert copy.level == 1 and copy.read().equals(z.read())
    assert copy.metadata() == z.metadata()
    assert copy.zoom_levels[copy.level] == z.zoom_levels[1]
    assert z.with_regions("chr21").read().num_rows == z.read().num_rows
    pytest.importorskip("dask.dataframe")
    assert len(z.to_dask().compute()) == z.read().num_rows


def test_zoom_is_the_only_way_to_make_a_bbizoom(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    for args in [(bw, 0), (fixtures / "sample.bw", 0), ()]:
        with pytest.raises(TypeError, match=r"zoom\(k\)"):
            ox.BbiZoom(*args)
    assert isinstance(bw.zoom(0), ox.BbiZoom)
    # A zoom keeps zoom(), since it describes the same file.
    assert bw.zoom(0).zoom(1).level == 1


def test_a_zoom_keeps_the_declared_regions(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    region = ("chr21", 9_000_000, 10_000_000)
    declared = bw.with_regions(region)
    z = declared.zoom(0)
    assert z.regions == declared.regions
    assert_same_rows(z.read(), bw.zoom(0).with_regions(region).read())
    copy = pickle.loads(pickle.dumps(z))
    assert copy.regions == z.regions and copy.read().equals(z.read())


def test_a_zoom_has_no_partitions(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    with pytest.raises(ValueError, match="partition"):
        bw.with_partitions(2).partition(0).zoom(0)
    assert bw.with_partitions(2).zoom(0).partitioning is None
    part = bw.zoom(0).with_partitions(2).partition(0)
    assert pickle.loads(pickle.dumps(part)).read().equals(part.read())


def test_bigbed_fields(fixtures):
    psl = ox.BigBedFile(fixtures / "bigPsl.bb")
    fields = psl.fields
    assert [f["name"] for f in fields] == [
        "oChromStart",
        "oChromEnd",
        "oStrand",
        "oChromSize",
        "oChromStarts",
        "oSequence",
        "oCDS",
        "chromSize",
        "match",
        "misMatch",
        "repMatch",
        "nCount",
    ]
    by_name = {f["name"]: f for f in fields}
    assert by_name["oChromStart"] == {
        "name": "oChromStart",
        "type": "u32",
        "list": False,
    }
    assert by_name["oChromStarts"] == {
        "name": "oChromStarts",
        "type": "i32",
        "list": True,
    }
    assert by_name["oSequence"]["type"] == "lstring"
    chain = ox.BigBedFile(fixtures / "bigChain.bb").fields
    assert [f["name"] for f in chain] == [
        "tSize",
        "qName",
        "qSize",
        "qStart",
        "qEnd",
        "chainScore",
    ]
    assert ox.BigBedFile(fixtures / "sample.bb").fields == []
    bed12 = ox.BigBedFile(fixtures / "bigPsl.bb", bed_schema="bed12+3")
    assert "BED12+1" in bed12.columns and bed12.fields == []
    assert not hasattr(ox.BigBedFile(fixtures / "sample.bb").zoom(0), "fields")
    # Each type word is one that BedFile accepts.
    for f in fields + chain:
        ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed3", fields=[f])


def test_bigbed_field_types_without_a_fixture():
    from oxbow.bbi import _field_type

    assert _field_type(pa.dictionary(pa.int32(), pa.string())) == {
        "type": "string",
        "list": False,
    }
    assert _field_type(pa.list_(pa.dictionary(pa.int32(), pa.string()))) == {
        "type": "string",
        "list": True,
    }
    assert _field_type(pa.list_(pa.int32(), 3)) == {"type": "i32[3]", "list": False}


@pytest.mark.parametrize("name", ["sample.bw", "sample.bb"])
def test_a_file_cut_short_is_an_error(fixtures, tmp_path, name):
    """A local file, whose size is known, that ends before its index or
    inside it, as an interrupted download does."""
    whole = (fixtures / name).read_bytes()
    index = int.from_bytes(whole[24:32], "little")
    cls = ox.BigWigFile if name.endswith("bw") else ox.BigBedFile
    path = tmp_path / name
    for cut in (index - 100, index, index + 20, index + 60):
        path.write_bytes(whole[:cut])
        bbi = cls(path)
        for read in (bbi.read, bbi.with_regions("chr21").read):
            with pytest.raises(ValueError, match="the file ends at byte"):
                read()


def test_a_bigwig_without_an_index(tmp_path):
    """libBigWig, and so pyBigWig, leaves the index offset at zero in a file
    with no records, which reads as empty, and in one it did not finish."""
    contig = b"chr1" + (0).to_bytes(4, "little") + (3000).to_bytes(4, "little")
    tree = [0x78CA8C91, 1, 4, 8, 1, 0, 0, 0]
    head = (
        (0x888FFC26).to_bytes(4, "little")
        + b"\x04\0\0\0"
        + b"".join(x.to_bytes(8, "little") for x in (64, 112, 0))
        + bytes(32)
        + b"".join(x.to_bytes(4, "little") for x in tree)
        + b"\x01\0\x01\0"
        + contig
    )
    path = tmp_path / "x.bw"
    path.write_bytes(head + bytes(8) + head[:4])
    bw = ox.BigWigFile(path)
    assert bw.contigs == [("chr1", 3000)]
    assert bw.read().num_rows == bw.with_regions("chr1:1-100").read().num_rows == 0
    assert bw.read().schema == bw.schema
    path.write_bytes(head + bytes(500))
    with pytest.raises(ValueError, match="not written to the end"):
        ox.BigWigFile(path).read()
