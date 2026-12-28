"""The kernel functions over the operator. A reader is read over each
zone group's regions, a result streams with stream=True, a strand dict
reads one input per strand, and a call warns once."""

from __future__ import annotations

import random
import warnings

import pyarrow as pa
import pyarrow.compute as pc
import pytest

import oxbow as ox


def _warned(call):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = call()
    return out, [str(x.message) for x in w]


def test_a_bam_over_tss_zones_reads_only_their_regions(fixtures, monkeypatch):
    bam = ox.BamFile(fixtures / "sample.bam")
    tss = pa.table(
        {
            "chrom": ["chr1", "chr3", "chr1"],
            "start": [10_500, 196_900, 946_400],
            "end": [10_700, 197_100, 946_600],
        }
    )
    g = ox.grid(tss, bins=4).with_zone_id().with_bin()
    want = ox.rasterize(bam.read(), grid=g, aggregates=["count", "bases_covered"])
    reads = []
    real_with = ox.BamFile.with_regions
    real_scan = ox.BamFile.scan

    def with_regions(self, regions):
        reads.append(regions.to_arrow().to_pylist())
        return real_with(self, regions)

    def scan(self, **kw):
        reads.append(kw.get("columns"))
        return real_scan(self, **kw)

    monkeypatch.setattr(ox.BamFile, "with_regions", with_regions)
    monkeypatch.setattr(ox.BamFile, "scan", scan)
    got = ox.rasterize(bam, grid=g, aggregates=["count", "bases_covered"])
    assert got.equals(want)
    # One read: the zones' regions, merged and sorted, and only the
    # coordinate columns.
    assert reads == [
        [
            {"chrom": "chr1", "start": 10_500, "end": 10_700},
            {"chrom": "chr1", "start": 946_400, "end": 946_600},
            {"chrom": "chr3", "start": 196_900, "end": 197_100},
        ],
        ["chrom", "start", "end"],
    ]


def _write_reads(path, spans):
    """An indexed BAM of one read per ``(start, end)``, on contig c1."""
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": []}
    header["SQ"] = [{"SN": c, "LN": 100_000} for c in ("c1", "c2")]
    header = pysam.AlignmentHeader.from_dict(header)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for n, (start, end) in enumerate(sorted(spans)):
            read = pysam.AlignedSegment(header)
            read.query_name, read.flag, read.mapping_quality = f"r{n}", 0, 60
            read.reference_id, read.reference_start = 0, start
            read.cigarstring = f"{end - start}M"
            read.query_sequence = "A" * (end - start)
            read.query_qualities = pysam.qualitystring_to_array("I" * (end - start))
            out.write(read)
    pysam.index(str(path))
    return ox.BamFile(path)


def test_a_read_over_a_declared_region_and_a_bin_that_do_not_meet_counts(tmp_path):
    bam = _write_reads(tmp_path / "x.bam", [(150, 300), (150, 180), (240, 300)])
    near = bam.with_regions(("c1", 100, 200))
    g = ox.grid({"chrom": ["c1"], "start": [250], "end": [260]}, bins=1)
    # Only the first read overlaps both.
    assert (
        ox.rasterize(near.read(), grid=g, aggregates="count")["count"][0].as_py() == 1
    )
    assert ox.rasterize(near, grid=g, aggregates="count")["count"][0].as_py() == 1


def test_a_declared_reader_gives_what_its_table_gives(tmp_path, monkeypatch):
    rng = random.Random(0)
    spans = []
    for _ in range(300):
        start = rng.randrange(0, 5_000)
        spans.append((start, start + rng.randrange(1, 400)))
    bam = _write_reads(tmp_path / "x.bam", spans)
    monkeypatch.setattr(ox.kernel, "_ZONES_PER_GROUP", 3)

    def intervals(n, width):
        starts = [rng.randrange(0, 5_000) for _ in range(n)]
        return {
            "chrom": ["c1"] * n,
            "start": starts,
            "end": [s + rng.randrange(1, width) for s in starts],
        }

    for n in range(60):
        declared = "c1" if n % 10 == 0 else intervals(rng.randrange(1, 6), 600)
        near = bam.with_regions(declared)
        g = ox.grid(intervals(rng.randrange(1, 8), 600), bins=3)
        aggregates = ["count", "bases_covered"]
        want = ox.rasterize(near.read(), grid=g, aggregates=aggregates)
        assert ox.rasterize(near, grid=g, aggregates=aggregates).equals(want), n


@pytest.mark.parametrize(
    "declared, zone, read",
    [
        # The zone lies in the declared region.
        (("chr1", 10_000, 20_000), (10_500, 10_700), (10_500, 10_700)),
        (("chr1", 0, None), (10_500, 10_700), (10_500, 10_700)),
        # The declared region is the smaller.
        (("chr1", 10_550, 10_600), (10_500, 20_000), (10_550, 10_600)),
        # The zone is the smaller, and its rows are checked.
        (("chr1", 10_550, 20_000), (10_500, 10_700), (10_500, 10_700)),
    ],
)
def test_the_smaller_of_the_declared_and_the_grid_regions_is_read(
    fixtures, monkeypatch, declared, zone, read
):
    bam = ox.BamFile(fixtures / "sample.bam").with_regions(declared)
    g = ox.grid({"chrom": ["chr1"], "start": [zone[0]], "end": [zone[1]]}, bins=2)
    want = ox.rasterize(bam.read(), grid=g, aggregates="count")
    seen = []
    real = ox.BamFile.with_regions

    def spy(self, regions):
        seen.append(regions.to_arrow().to_pylist())
        return real(self, regions)

    monkeypatch.setattr(ox.BamFile, "with_regions", spy)
    assert ox.rasterize(bam, grid=g, aggregates="count").equals(want)
    assert seen == [[{"chrom": "chr1", "start": read[0], "end": read[1]}]]


def test_one_partition_is_read_as_it_is(fixtures):
    bam = ox.BamFile(fixtures / "partition" / "multi.bam").with_partitions(4)
    g = ox.grid(contigs=bam.contigs, bin_size=10_000)
    parts = [bam.partition(i) for i in range(bam.num_partitions)]
    assert len(parts) > 1
    with warnings.catch_warnings():
        # The unplaced reads have no place in the grid.
        warnings.simplefilter("ignore")
        counts = [
            ox.rasterize(p, grid=g, aggregates="count")["count"].to_pylist()
            for p in parts
        ]
    whole = ox.rasterize(bam, grid=g, aggregates="count")["count"].to_pylist()
    assert [sum(c) for c in zip(*counts, strict=True)] == whole


def test_tables_and_streams_are_in_zone_order(fixtures, monkeypatch):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    zones = pa.table(
        {
            "chrom": ["chr21"] * 5,
            "start": [30_000_000, 9_400_000, 20_000_000, 10_900_000, 9_480_000],
            "end": [30_100_000, 9_500_000, 20_100_000, 11_000_000, 9_490_000],
        }
    )
    g = ox.grid(zones, bins=3).with_zone_id().with_bin()
    whole = ox.resample(bw.read(), grid=g, signal="value", statistics="mean")
    assert whole.column("zone_id").to_pylist() == [
        z for z in range(5) for _ in range(3)
    ]
    monkeypatch.setattr(ox.kernel, "_ZONES_PER_GROUP", 2)
    s = ox.resample(bw, grid=g, signal="value", statistics="mean", stream=True)
    assert isinstance(s, pa.RecordBatchReader)
    assert s.schema.equals(whole.schema, check_metadata=True)
    batches = list(s)
    assert [b.num_rows for b in batches] == [6, 6, 3]
    assert pa.Table.from_batches(batches).equals(whole)
    # A stream input is read once, as one group.
    stream = bw.read().to_reader()
    assert ox.resample(stream, grid=g, signal="value", statistics="mean").equals(whole)


def test_an_error_after_some_bins_gives_no_table():
    # The second zone holds an overlap; the first does not.
    sig = pa.table(
        {
            "chrom": ["c"] * 3,
            "start": [0, 100, 105],
            "end": [10, 110, 120],
            "value": [1.0, 2.0, 3.0],
        }
    )
    g = ox.grid({"chrom": ["c", "c"], "start": [0, 100], "end": [10, 120]}, bins=2)
    with pytest.raises(ValueError, match="overlap"):
        ox.resample(sig, grid=g, signal="value", statistics="mean")
    # Streamed, the error is raised as the stream is read.
    s = ox.resample(sig, grid=g, signal="value", statistics="mean", stream=True)
    with pytest.raises(ValueError, match="overlap"):
        s.read_all()


def _stranded_zones():
    return pa.table(
        {
            "chrom": ["chr21"] * 3,
            "start": [9_480_000, 9_480_000, 10_390_000],
            "end": [9_490_000, 9_490_000, 10_400_000],
            "strand": ["+", "-", "+"],
        }
    )


def test_a_strand_dict_reads_one_input_per_strand(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    signal = bw.read()
    doubled = signal.set_column(
        signal.schema.get_field_index("value"),
        "value",
        pc.multiply(signal.column("value"), 2),
    )
    g = ox.grid(_stranded_zones(), bins=2, orient="strand").with_zone_id()
    plus = ox.resample(signal, grid=g, signal="value", statistics="mean")
    minus = ox.resample(doubled, grid=g, signal="value", statistics="mean")
    both = ox.resample(
        {"+": signal, "-": doubled}, grid=g, signal="value", statistics="mean"
    )
    pick = [
        (plus if s == "+" else minus).slice(2 * i, 2)
        for i, s in enumerate(_stranded_zones().column("strand").to_pylist())
    ]
    assert both.to_pylist() == pa.concat_tables(pick).to_pylist()
    # A reader on each side, read over its strand's zones only.
    assert ox.resample(
        {"+": bw, "-": doubled}, grid=g, signal="value", statistics="mean"
    ).equals(both)
    # In zone form, and through ox.slice.
    gz = g.as_zones()
    zf = ox.resample(
        {"+": signal, "-": doubled}, grid=gz, signal="value", statistics="mean"
    )
    zp = ox.resample(signal, grid=gz, signal="value", statistics="mean").column("mean")
    zm = ox.resample(doubled, grid=gz, signal="value", statistics="mean").column("mean")
    assert zf.column("mean").to_pylist() == [
        zp[0].as_py(),
        zm[1].as_py(),
        zp[2].as_py(),
    ]
    sl = ox.slice(
        {"+": signal, "-": doubled}, _stranded_zones(), signal="value", orient="strand"
    )
    one = ox.slice(signal, _stranded_zones(), signal="value", orient="strand")
    two = ox.slice(doubled, _stranded_zones(), signal="value", orient="strand")
    assert sl.column("value").to_pylist() == [
        one.column("value")[0].as_py(),
        two.column("value")[1].as_py(),
        one.column("value")[2].as_py(),
    ]


def test_a_strand_dict_needs_an_oriented_grid_and_resample():
    sig = pa.table({"chrom": ["c"], "start": [0], "end": [10], "value": [1.0]})
    z = {"chrom": ["c", "c"], "start": [0, 0], "end": [10, 10], "strand": ["+", "?"]}
    d = {"+": sig, "-": sig}
    with pytest.raises(ValueError, match="needs an oriented grid"):
        ox.resample(d, grid=ox.grid(z, bins=1), signal="value", statistics="mean")
    with pytest.raises(ValueError, match="zone 1: a strand dict needs every zone on"):
        ox.resample(
            d,
            grid=ox.grid(z, bins=1, orient="strand"),
            signal="value",
            statistics="mean",
        )
    plus = {"chrom": ["c"], "start": [0], "end": [10], "strand": ["+"]}
    with pytest.raises(TypeError, match="a strand dict is taken by resample and slice"):
        ox.rasterize(d, grid=ox.grid(plus, bins=1, orient="strand"), aggregates="count")
    other = sig.set_column(3, "value", pa.array([1.0], pa.float32()))
    with pytest.raises(ValueError, match="different output columns"):
        ox.resample(
            {"+": sig, "-": other},
            grid=ox.grid(plus, bins=1, orient="strand"),
            signal="value",
            statistics="value",
        )


def test_one_warning_per_call():
    t = pa.table(
        {
            "chrom": ["c", "c", None, "d"],
            "start": [0, 5, 0, 0],
            "end": [10, 500, 1, 1],
        }
    )
    g = ox.grid(contigs=[("c", 100)], bins=2)
    _, w = _warned(lambda: ox.rasterize(t, grid=g, aggregates="count"))
    want = (
        "input rows: 1 lie on a contig not in the grid's contigs and were dropped; "
        "1 extend past their contig and were cut to it; "
        "1 have a null chrom, start or end and were dropped"
    )
    assert w == [want]
    # A reader read in several groups counts a row once for each group
    # whose regions hold it, so the counts are minimums.
    counts = {"unknown_contig": 0, "clipped": 2, "null_locus": 0}
    _, w = _warned(lambda: ox.kernel._warn(counts, 3, [], set(), 2))
    assert w == ["input rows: at least 2 extend past their contig and were cut to it"]
