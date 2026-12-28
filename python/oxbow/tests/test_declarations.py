"""The common declaration form, {name, type, list}, gives the same tables as
each reader's native form, and refuses what a format cannot hold."""

import pyarrow as pa
import pytest
from _arrow import pylist, struct_type

import oxbow as ox


def test_vcf_common_form(tmp_path):
    header = "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    p = tmp_path / "d.vcf"
    p.write_text(header + "c\t5\t.\tA\tG,T\t.\t.\tXI=3;XF=0.5,0.25;XS=hi;XB\n")
    native = ox.VcfFile(
        p,
        info_fields=[
            ("XI", "1", "Integer"),
            ("XF", "A", "Float"),
            ("XS", "1", "String"),
            ("XB", "0", "Flag"),
        ],
    ).read()
    common = ox.VcfFile(
        p,
        info_fields=[
            {"name": "XI", "type": int},
            {"name": "XF", "type": "float", "list": True},
            {"name": "XS", "type": str},
            {"name": "XB", "type": bool},
        ],
    ).read()
    assert common.equals(native)
    with pytest.raises(ValueError, match="VCF cannot hold .XI. as bytes"):
        ox.VcfFile(p, info_fields=[{"name": "XI", "type": bytes}]).read()


def test_sam_common_form(fixtures):
    native = (
        ox.BamFile(fixtures / "sample.bam", tags=[("NM", "i"), ("MD", "Z")])
        .with_regions("chr1")
        .read()
    )
    common = (
        ox.BamFile(
            fixtures / "sample.bam",
            # "key" is an alias of "name" that FieldDecl cannot express: it
            # runs, and a checker flags it.
            tags=[{"name": "NM", "type": int}, {"key": "MD", "type": "string"}],  # pyright: ignore[reportArgumentType]
        )
        .with_regions("chr1")
        .read()
    )
    assert common.equals(native)
    with pytest.raises(ValueError, match="SAM cannot hold .XX. as a list of strings"):
        ox.BamFile(
            fixtures / "sample.bam",
            tags=[{"name": "XX", "type": "string", "list": True}],
        )


def test_gff_common_form(fixtures):
    path = fixtures / "sample.sorted.gff.gz"
    native = (
        ox.GffFile(path, attributes=["gene_name", ("tag", "list")])
        .with_regions("chr1")
        .read()
    )
    common = (
        ox.GffFile(
            path,
            attributes=[
                {"name": "gene_name", "type": str},
                {"name": "tag", "type": "string", "list": True},
            ],
        )
        .with_regions("chr1")
        .read()
    )
    assert common.equals(native)
    with pytest.raises(ValueError, match="attributes: GFF cannot hold .level."):
        ox.GffFile(path, attributes=[{"name": "level", "type": int}])


@pytest.mark.parametrize(
    "entry",
    [{"name": "gene_id", "type": "int"}, ("gene_id", "int")],
    ids=["common", "pair"],
)
def test_gtf_attribute_type_error_names_the_argument(fixtures, entry):
    path = fixtures / "sample.sorted.gtf.gz"
    message = r"^attributes: GTF cannot hold 'gene_id' as 'int'\."
    with pytest.raises(ValueError, match=message):
        ox.GtfFile(path, attributes=[entry])
    with pytest.raises(ValueError, match=message):
        ox.GtfFile(path).with_attributes([entry])


def test_vcf_discovery_infers_the_common_form(tmp_path):
    header = "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    p = tmp_path / "u.vcf"
    p.write_text(
        header
        + "c\t5\t.\tA\tG\t.\t.\tXI=3;XF=0.5;XL=1,2;XS=a;XB\nc\t9\t.\tC\tT\t.\t.\tXI=4;XF=2;XL=3;XS=b;XB\n"
    )
    found = ox.VcfFile(p).discover_info_fields()
    assert found == [
        {"name": "XI", "type": "int", "list": False},
        {"name": "XF", "type": "float", "list": False},
        {"name": "XL", "type": "int", "list": True},
        {"name": "XS", "type": "string", "list": False},
        {"name": "XB", "type": "bool", "list": False},
    ]
    t = ox.VcfFile(p, info_fields=found).read()
    assert t.column("info").to_pylist()[0] == {
        "XI": 3,
        "XF": 0.5,
        "XL": [1, 2],
        "XS": "a",
        "XB": True,
    }


def test_sam_discovery_leaves_mixed_types_to_the_catch_all(tmp_path):
    head = "@SQ\tSN:c1\tLN:100\n"
    rec = "r{}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t{}\n"
    path = tmp_path / "d.sam"
    path.write_text(
        head
        + rec.format(1, "NM:i:0\tXS:i:5\tML:B:C,1,2")
        + rec.format(2, "NM:i:1\tXS:A:+\tMD:Z:4")
    )
    with pytest.warns(UserWarning, match="XS"):
        found = ox.SamFile(path).discover_tags()
    assert found == [
        {"name": "NM", "type": "int", "list": False},
        {"name": "ML", "type": "int", "list": True},
        {"name": "MD", "type": "string", "list": False},
    ]
    t = ox.SamFile(path).with_tags(found, undeclared=True).read()
    assert t.column("tags").to_pylist()[0] == {"NM": 0, "ML": [1, 2], "MD": None}
    assert dict(pylist(t.column("tags_other"))[1]) == {"XS": "A:+"}


def test_whole_file_discovery(tmp_path):
    # A tag that first appears in the last record is found only when the
    # whole file is read.
    head = "@SQ\tSN:c1\tLN:100\n"
    rec = "r{}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t{}\n"
    path = tmp_path / "w.sam"
    path.write_text(
        head
        + "".join(rec.format(i, "NM:i:0") for i in range(50))
        + rec.format(50, "NM:i:1\tXL:B:f,1.5,2")
    )
    sam = ox.SamFile(path)
    assert [d["name"] for d in sam.discover_tags(10)] == ["NM"]
    whole = [
        {"name": "NM", "type": "int", "list": False},
        {"name": "XL", "type": "float", "list": True},
    ]
    assert sam.discover_tags(-1) == whole
    assert [
        f.name for f in struct_type(sam.with_tags(ox.discover(-1)).schema, "tags")
    ] == [d["name"] for d in whole]


def test_whole_file_discovery_in_constructor(tmp_path):
    # As test_whole_file_discovery: the tag in the last record is found
    # when the constructor is asked to read the whole file.
    head = "@SQ\tSN:c1\tLN:100\n"
    rec = "r{}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t{}\n"
    path = tmp_path / "w.sam"
    path.write_text(
        head
        + "".join(rec.format(i, "NM:i:0") for i in range(50))
        + rec.format(50, "NM:i:1\tXL:B:f,1.5,2")
    )
    sam = ox.SamFile(path, tags=ox.discover(-1))
    assert sam.tags == [
        {"name": "NM", "type": "int", "list": False},
        {"name": "XL", "type": "float", "list": True},
    ]


@pytest.mark.parametrize("how", ["constructor", "builder"])
def test_discovery_warning_points_at_the_callers_line(tmp_path, how):
    """The warning for a tag of mixed types names the line that asked for
    discovery, whether a constructor or a builder asked."""
    head = "@SQ\tSN:c1\tLN:100\n"
    rec = "r{}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t{}\n"
    path = tmp_path / "x.sam"
    path.write_text(head + rec.format(1, "XS:i:5") + rec.format(2, "XS:A:+"))
    if how == "constructor":
        with pytest.warns(UserWarning, match="XS") as caught:
            ox.SamFile(path, tags=True)
    else:
        sam = ox.SamFile(path)
        with pytest.warns(UserWarning, match="XS") as caught:
            sam.with_tags()
    assert [w.filename for w in caught] == [__file__]


def test_discover_is_a_value_with_its_own_row_count():
    assert (
        ox.discover() == ox.discover(1024) and repr(ox.discover(-1)) == "discover(-1)"
    )
    with pytest.raises(ValueError, match="-1 for the whole file"):
        ox.discover(-2)


@pytest.mark.parametrize(
    "scan_rows", [True, "3", "x", 2.0, None], ids=["bool", "str", "x", "float", "None"]
)
def test_discover_refuses_a_count_that_is_not_an_int(scan_rows):
    # Not converted with int().
    with pytest.raises(
        TypeError, match=f"^scan_rows must be an int, not {type(scan_rows).__name__}$"
    ):
        ox.discover(scan_rows)


def test_with_attributes_discovers_by_default(fixtures):
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz")
    found = [d["name"] for d in gff.discover_attributes()]
    names = lambda f: [x.name for x in f.schema.field("attributes").type]
    assert names(gff.with_attributes()) == found
    assert names(gff.with_attributes(ox.discover(-1))) == [
        d["name"] for d in gff.discover_attributes(-1)
    ]
    assert gff.with_attributes([]).schema.field("attributes").type == pa.struct([])


def test_with_info_fields_takes_the_header_by_default(tmp_path):
    path = tmp_path / "x.vcf"
    path.write_text(
        "##fileformat=VCFv4.3\n"
        "##contig=<ID=c1,length=100>\n"
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "c1\t1\t.\tA\tC\t.\tPASS\tDP=3;XX=1.5\n"
    )
    vcf = ox.VcfFile(path, info_fields=[])
    declared = vcf.with_info_fields().info_fields
    assert declared is not False
    assert [f["name"] for f in declared] == ["DP"]
    found = vcf.with_info_fields(ox.discover())
    assert found.info_fields is not False
    assert [(f["name"], f["type"]) for f in found.info_fields] == [
        ("DP", "int"),
        ("XX", "float"),
    ]
    assert found.read().column("info").to_pylist() == [{"DP": 3, "XX": 1.5}]


def test_discovery_of_no_records_is_empty(fixtures):
    # Discovery of 0 records reads none and finds no keys.
    bam = ox.BamFile(fixtures / "sample.bam")
    assert bam.discover_tags(0) == []
