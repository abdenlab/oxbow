"""IntervalFile, the generic reader, against BedFile and GtfFile on the same files."""

import gzip

import pytest

import oxbow as ox
from oxbow import io as oxio

BED_FIELDS = [
    None,
    None,
    None,
    ("name", "string"),
    ("score", "string"),
    ("strand", "string"),
    ("thick_start", "i64"),
    ("thick_end", "i64"),
    ("rgb", "string"),
]


def test_interval_fields_round_trip(fixtures):
    """``fields`` gives each declaration as a dict, or ``None`` for a column
    left out, and the constructor accepts that list back."""
    path = fixtures / "sample.bed.gz"
    gen = ox.IntervalFile(
        path,
        fields=[None, None, None, ("name", "str"), {"name": "score", "type": int}],
    )
    assert gen.fields == [
        None,
        None,
        None,
        {"name": "name", "type": "str", "list": False},
        {"name": "score", "type": "int", "list": False},
    ]
    again = ox.IntervalFile(path, fields=gen.fields)
    assert again.schema == gen.schema
    assert again.fields == gen.fields


def test_bed_through_the_generic_reader(fixtures):
    bed = ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed9")
    gen = ox.IntervalFile(fixtures / "sample.bed.gz", fields=BED_FIELDS)
    assert gen.has_index and gen.layout == {
        "chrom_column": 1,
        "start_column": 2,
        "end_column": 3,
        "zero_based": True,
        "comment_prefix": "#",
        "skip_lines": 0,
        "delimiter": "\t",
    }
    assert gen.columns == [
        "chrom",
        "start",
        "end",
        "name",
        "score",
        "strand",
        "thick_start",
        "thick_end",
        "rgb",
    ]
    for region in ["chr1", ("chr1", 1_100_000, 1_600_000), None]:
        a, b = (
            gen.with_regions(region).read().to_pylist(),
            bed.with_regions(region).read().to_pylist(),
        )
        assert [
            (
                r["chrom"],
                r["start"],
                r["end"],
                r["name"],
                r["thick_start"],
                r["thick_end"],
            )
            for r in a
        ] == [
            (
                r["chrom"],
                r["start"],
                r["end"],
                r["name"],
                r["thick_start"],
                r["thick_end"],
            )
            for r in b
        ]
        assert all(r["score"] is None and r["strand"] is None for r in a)
    assert gen.with_regions("chr1").read().column("rgb").to_pylist()[0] == "226,56,56"
    assert ox.IntervalFile(fixtures / "sample.bed.gz", fields=BED_FIELDS).with_regions(
        "chr1"
    ).read(columns=["name", "start"]).column_names == ["name", "start"]


def test_one_based_layout_and_plain_text(fixtures, tmp_path):
    gtf = ox.GtfFile(fixtures / "sample.sorted.gtf.gz")
    fields = [
        None,
        ("source", "string"),
        ("type", "string"),
        None,
        None,
        ("score", "f64"),
        ("strand", "string"),
    ]
    gen = ox.IntervalFile(fixtures / "sample.sorted.gtf.gz", fields=fields)
    assert gen.layout["zero_based"] is False and gen.layout["end_column"] == 5
    a, b = (
        gen.with_regions("chr1").read().to_pylist(),
        gtf.with_regions("chr1").read().to_pylist(),
    )
    assert [(r["start"], r["end"], r["type"], r["strand"]) for r in a] == [
        (r["start"], r["end"], r["type"], r["strand"]) for r in b
    ]
    assert all(r["score"] is None for r in a)
    plain = tmp_path / "plain.gtf"
    plain.write_bytes(gzip.decompress((fixtures / "sample.sorted.gtf.gz").read_bytes()))
    with pytest.raises(ValueError):
        ox.IntervalFile(plain, fields=fields)
    p = ox.IntervalFile(
        oxio.LocalFile(plain, window=900),
        fields=fields,
        chrom_column=1,
        start_column=4,
        end_column=5,
        zero_based=False,
    )
    assert not p.has_index and p.metadata() == {}
    assert p.read().to_pylist() == gen.read().to_pylist()
    with pytest.raises(ValueError):
        ox.IntervalFile(
            plain, fields=[("chrom", "string")], chrom_column=1, start_column=4
        )


def test_exact_and_common_field_types(fixtures):
    """Positional fields take an exact type in any of three vocabularies, or
    the common form at the default widths; a bare int has no width."""
    path = fixtures / "sample.bed.gz"
    exact = (
        ox.IntervalFile(
            path,
            fields=[
                None,
                None,
                None,
                ("name", "str"),
                ("score", "ushort"),
                None,
                ("thick_start", "Int64"),
            ],
        )
        .with_regions("chr1")
        .read()
    )
    assert [
        str(exact.schema.field(n).type) for n in ("name", "score", "thick_start")
    ] == ["string", "uint16", "int64"]
    common = (
        ox.IntervalFile(
            path,
            fields=[
                None,
                None,
                None,
                {"name": "name", "type": str},
                {"name": "score", "type": int},
            ],
        )
        .with_regions("chr1")
        .read()
    )
    assert str(common.schema.field("score").type) == "int64"
    with pytest.raises(ValueError, match="int32"):
        ox.IntervalFile(path, fields=[None, None, None, None, ("score", "int")])


def test_an_unindexed_file_has_0_based_starts(fixtures, tmp_path):
    """Without an index, starts are 0-based, as in BED."""
    plain = tmp_path / "plain.bed"
    plain.write_bytes(gzip.decompress((fixtures / "sample.bed.gz").read_bytes()))
    p = ox.IntervalFile(
        plain, fields=BED_FIELDS, chrom_column=1, start_column=2, end_column=3
    )
    assert p.layout["zero_based"]
    indexed = ox.IntervalFile(fixtures / "sample.bed.gz", fields=BED_FIELDS)
    assert p.read().to_pylist() == indexed.read().to_pylist()


def test_skip_lines_and_a_delimiter():
    """Header lines are skipped by count, whatever they hold, and columns
    can be split on another character."""
    text = b"chrom,pos,id\nc1,10,a\nc1,20,b\nc2,5,c\n"
    snps = ox.IntervalFile(
        text,
        fields=[None, None, ("id", "str")],
        chrom_column=1,
        start_column=2,
        zero_based=False,
        skip_lines=1,
        delimiter=",",
    )
    assert snps.read().to_pylist() == [
        {"chrom": "c1", "start": 9, "end": 10, "id": "a"},
        {"chrom": "c1", "start": 19, "end": 20, "id": "b"},
        {"chrom": "c2", "start": 4, "end": 5, "id": "c"},
    ]
    with pytest.raises(ValueError, match="not an integer"):
        ox.IntervalFile(
            text,
            fields=[None, None, ("id", "str")],
            chrom_column=1,
            start_column=2,
            delimiter=",",
        ).read()
    with pytest.raises(ValueError, match="one ASCII character"):
        ox.IntervalFile(text, fields=[], chrom_column=1, start_column=2, delimiter="→")


def test_skip_lines_from_the_index(tmp_path):
    """A tabix header's skip_lines is applied to a whole read."""
    pysam = pytest.importorskip("pysam")
    path = tmp_path / "snps.tsv"
    path.write_text("chrom\tpos\tid\nc1\t10\ta\nc1\t20\tb\n")
    pysam.tabix_index(str(path), seq_col=0, start_col=1, end_col=1, line_skip=1)
    snps = ox.IntervalFile(str(path) + ".gz", fields=[None, None, ("id", "str")])
    assert snps.metadata()["index"]["skip_lines"] == 1
    assert [r["id"] for r in snps.read().to_pylist()] == ["a", "b"]
    assert [r["id"] for r in snps.with_regions("c1:15-25").read().to_pylist()] == ["b"]


CSV_FIELDS = [None, None, None, ("name", "str")]


def _csv_with_header(tmp_path):
    path = tmp_path / "x.csv"
    path.write_text("chrom,start,end,name\nchr1,10,20,a\nchr1,30,40,b\nchr2,5,9,c\n")
    return path


def test_layout_gives_skip_lines_and_delimiter(tmp_path):
    path = _csv_with_header(tmp_path)
    f = ox.IntervalFile(
        path,
        index=False,
        fields=CSV_FIELDS,
        chrom_column=1,
        start_column=2,
        end_column=3,
        skip_lines=1,
        delimiter=",",
    )
    assert f.layout["skip_lines"] == 1
    assert f.layout["delimiter"] == ","


def test_layout_reopens_the_same_file(tmp_path):
    # Without an index: in `layout`, end_column None means no end column,
    # while in the constructor it means "take it from the index".
    path = _csv_with_header(tmp_path)
    f = ox.IntervalFile(
        path,
        index=False,
        fields=CSV_FIELDS,
        chrom_column=1,
        start_column=2,
        end_column=3,
        skip_lines=1,
        delimiter=",",
    )
    again = ox.IntervalFile(path, index=False, fields=f.fields, **f.layout)
    assert again.schema == f.schema
    assert again.read() == f.read()
    assert f.read().num_rows == 3
