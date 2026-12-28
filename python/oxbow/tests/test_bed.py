"""BedFile against the raw lines pysam's tabix reader returns."""

import pysam
import pytest

import oxbow as ox
from oxbow import io as oxio


@pytest.fixture(scope="module")
def lines(fixtures):
    with pysam.TabixFile(str(fixtures / "sample.bed.gz")) as f:
        return [line.split("\t") for line in f.fetch("chr1")]


def test_bed9_matches_lines(fixtures, lines):
    bed = ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed9")
    assert bed.columns == [
        "chrom",
        "start",
        "end",
        "name",
        "score",
        "strand",
        "thick_start",
        "thick_end",
        "item_rgb",
    ]
    t = bed.with_regions("chr1").read()
    assert t.num_rows == len(lines) > 0
    rows = t.to_pylist()
    assert [(r["chrom"], r["start"], r["end"], r["name"]) for r in rows] == [
        (f[0], int(f[1]), int(f[2]), f[3]) for f in lines
    ]
    assert all(r["score"] is None and r["strand"] is None for r in rows)
    assert [(r["thick_start"], r["thick_end"]) for r in rows] == [
        (int(f[6]), int(f[7])) for f in lines
    ]
    assert [r["item_rgb"] for r in rows] == [
        [int(x) for x in f[8].split(",")] for f in lines
    ]


def test_rest_holds_the_remainder(fixtures, lines):
    bed = ox.BedFile(fixtures / "sample.bed.gz")
    assert bed.bed_schema == "bed3+"
    assert bed.columns == ["chrom", "start", "end", "rest"]
    t = bed.with_regions("chr1").read()
    assert t.column("rest").to_pylist() == ["\t".join(f[3:]) for f in lines]
    assert (
        ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed9")
        .with_regions("chr1")
        .read()
        .num_rows
        == t.num_rows
    )


def test_projection_and_regions(fixtures):
    bed = ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed6")
    assert bed.with_regions("chr1").read(columns=["name", "start"]).column_names == [
        "name",
        "start",
    ]
    whole = ox.BedFile(fixtures / "sample.bed.gz").with_regions("chr1").read()
    part = (
        ox.BedFile(fixtures / "sample.bed.gz")
        .with_regions(("chr1", 1_100_000, 1_600_000))
        .read()
    )
    assert 0 < part.num_rows < whole.num_rows
    assert (
        part
        == ox.BedFile(fixtures / "sample.bed.gz")
        .with_regions("chr1:1100001-1600000")
        .read()
    )
    with pytest.raises(ValueError):
        ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed2")


def test_header_and_contigs(fixtures):
    bed = ox.BedFile(fixtures / "sample.bed.gz")
    h = bed.metadata()["index"]
    assert h["format"] == "generic" and h["zero_based"] is True
    assert (h["chrom_column"], h["start_column"], h["end_column"]) == (1, 2, 3)
    assert all(length is None for _, length in bed.contigs), (
        "a tabix index stores no lengths"
    )
    assert "chr1" in dict(bed.contigs)


def test_whole_file_and_plain_text(fixtures, tmp_path):
    import gzip

    bed = ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed9")
    whole = bed.read()
    with pysam.TabixFile(str(fixtures / "sample.bed.gz")) as f:
        assert whole.num_rows == sum(1 for c in f.contigs for _ in f.fetch(c)) == 66
    assert whole.column("chrom").to_pylist()[:1] == ["chr1"]
    lines = gzip.decompress((fixtures / "sample.bed.gz").read_bytes()).decode()
    plain = tmp_path / "plain.bed"
    plain.write_text(
        "browser position chr1:1-1000\ntrack name=test\n# a comment\n" + lines
    )
    p = ox.BedFile(oxio.LocalFile(plain, window=500), bed_schema="bed9")
    assert not p.has_index and p.contigs == [] and p.metadata() == {}
    assert p.read().to_pylist() == whole.to_pylist()
    # Without an index, a region is read by scanning the whole file.
    with pytest.warns(UserWarning, match="no index"):
        got = p.with_regions("chr1").read()
    assert got.to_pylist() == bed.with_regions("chr1").read().to_pylist()


def test_named_set_and_fields(tmp_path):
    """A named set types its attributes; the
    caller's fields follow; rest keeps what follows them."""
    plain = tmp_path / "peaks.bed"
    plain.write_text(
        "c1\t10\t20\tp1\t100\t+\t5.5\t-1\t-1\t3\t.\tx\ty\n"
        "c1\t30\t40\t.\t0\t.\t1.25\t2.5\t0.5\t-1\tnote\tz\n"
    )
    gz = tmp_path / "peaks.bed.gz"
    pysam.tabix_compress(str(plain), str(gz))
    pysam.tabix_index(str(gz), preset="bed", force=True)
    t = (
        ox.BedFile(gz, bed_schema="narrowPeak", fields=[("note", "str")])
        .with_regions("c1")
        .read()
    )
    assert t.column_names[6:] == ["signal_value", "p_value", "q_value", "peak", "note"]
    assert (
        str(t.schema.field("signal_value").type) == "float"
        and str(t.schema.field("peak").type) == "int32"
    )
    assert t.column("p_value").to_pylist() == [-1.0, 2.5], "-1 kept"
    assert t.column("note").to_pylist() == [".", "note"], "a string attribute keeps '.'"
    plus = (
        ox.BedFile(gz, bed_schema="bed6+", fields=[{"name": "signal", "type": float}])
        .with_regions("c1")
        .read()
    )
    assert (
        plus.column("signal").to_pylist() == [5.5, 1.25]
        and str(plus.schema.field("signal").type) == "double"
    )
    assert plus.column("rest").to_pylist()[0] == "-1\t-1\t3\t.\tx\ty"
    numbered = ox.BedFile(gz, bed_schema="BED6+2").with_regions("c1").read()
    assert numbered.column_names[6:] == ["BED6+1", "BED6+2"]
    # Each plain form takes a declared extension after its own columns.
    plain = (
        ox.BedFile(gz, bed_schema="bed6", fields=[("signal", "f32"), ("p", "f64")])
        .with_regions("c1")
        .read()
    )
    assert (
        plain.column_names[6:] == ["signal", "p"] and "rest" not in plain.column_names
    )
    anon = (
        ox.BedFile(gz, bed_schema="bed6+1", fields=[("p", "f64")])
        .with_regions("c1")
        .read()
    )
    assert anon.column_names[6:] == ["BED6+1", "p"]
    assert anon.column("BED6+1").to_pylist() == ["5.5", "1.25"] and anon.column(
        "p"
    ).to_pylist() == [-1.0, 2.5]


@pytest.mark.parametrize("value", ["ab", None, {"name": "x"}, 3])
def test_bed_fields_not_a_list_is_type_error(fixtures, value):
    """``fields`` is a list of declarations: a string is not split into
    characters."""
    with pytest.raises(TypeError, match="fields"):
        ox.BedFile(fixtures / "sample.bed.gz", fields=value)


def test_bed_fields_round_trip(fixtures):
    """``fields`` gives the declaration in one form, which the constructor
    accepts back with ``bed_schema`` to make the same schema."""
    path = fixtures / "sample.bed.gz"
    bed = ox.BedFile(
        path,
        bed_schema="bed6",
        fields=[("signal", "f32"), {"name": "p", "type": float}],
    )
    assert bed.fields == [
        {"name": "signal", "type": "f32", "list": False},
        {"name": "p", "type": "float", "list": False},
    ]
    again = ox.BedFile(path, bed_schema=bed.bed_schema, fields=bed.fields)
    assert again.schema == bed.schema
    assert again.fields == bed.fields
    assert ox.BedFile(path).fields == []


@pytest.mark.parametrize(
    "make",
    [
        # schema= is wrong on purpose: the test checks its error.
        lambda f: ox.BedFile(f / "sample.bed.gz", schema="bed6"),  # pyright: ignore[reportCallIssue]
        lambda f: ox.BigBedFile(f / "sample.bb", schema="bed3+"),  # pyright: ignore[reportCallIssue]
    ],
    ids=["bed", "bigbed"],
)
def test_bed_and_bigbed_refuse_schema_keyword(fixtures, make):
    """The layout is ``bed_schema``: ``schema`` is the Arrow schema."""
    with pytest.raises(TypeError, match="schema"):
        make(fixtures)
