"""VcfFile against pysam on the fixtures."""

import gzip

import pyarrow as pa
import pysam
import pytest
from _arrow import pylist, struct_type

import oxbow as ox
from oxbow import io as oxio


def _declared(reader, kind: str) -> list[str]:
    """The keys the header declares, in header order: ``"infos"`` or
    ``"formats"``."""
    return list(reader.metadata()["header"][kind])


REGION = ("1", 0, 2_000_000)


def call(gt):
    # `./.` is [None, None]; a GT of `.` alone is a null struct
    return None if tuple(gt) == (None,) else list(gt)


def filters(rec):
    keys = list(rec.filter.keys())
    return [] if keys == ["PASS"] else (keys or None)


@pytest.fixture(scope="module")
def vcf(fixtures):
    return ox.VcfFile(fixtures / "sample.vcf.gz", info_fields=True)


@pytest.fixture(scope="module")
def records(fixtures):
    with pysam.VariantFile(str(fixtures / "sample.vcf.gz")) as f:
        return list(f.fetch(*REGION))


def test_sites_match_pysam(vcf, records):
    t = vcf.with_regions(REGION).read()
    assert t.num_rows == len(records) > 0
    rows = t.to_pylist()
    assert [r["start"] for r in rows] == [rec.start for rec in records]
    assert [r["end"] for r in rows] == [rec.stop for rec in records]
    assert [r["ref"] for r in rows] == [rec.ref for rec in records]
    assert [r["alt"] for r in rows] == [list(rec.alts) for rec in records]
    assert [r["id"] for r in rows] == [[rec.id] if rec.id else [] for rec in records]
    assert [round(r["qual"], 1) for r in rows] == [
        round(rec.qual, 1) for rec in records
    ]
    # PASS is the empty list, `.` is null, else the failed filters
    assert [r["filter"] for r in rows] == [filters(rec) for rec in records]
    assert [r["info"]["DP"] for r in rows] == [rec.info["DP"] for rec in records]
    assert [r["info"]["AC"] for r in rows] == [list(rec.info["AC"]) for rec in records]


def test_defaults_have_no_keyed_columns(fixtures):
    # The declarations and the header dict both come from the core's parsed
    # header; test_header_dict checks the dict itself.
    bare = ox.VcfFile(fixtures / "sample.vcf.gz")
    assert "info" not in bare.columns
    assert "genotypes" not in bare.columns
    assert bare.info_fields is False
    assert bare.samples is False
    # genotype_fields=True is in force even with no samples (section 3).
    assert bare.genotype_fields is not False
    assert [d["name"] for d in bare.genotype_fields] == _declared(bare, "formats")
    # with_info_fields() declares every key the header declares.
    info = bare.with_info_fields()
    assert info.info_fields is not False
    names = [d["name"] for d in info.info_fields]
    assert names == _declared(bare, "infos")
    assert names == [f.name for f in struct_type(info.schema, "info")]
    assert {"name": "DP", "type": "int", "list": False} in info.info_fields
    assert {"name": "AC", "type": "int", "list": True} in info.info_fields, "Number=A"
    assert bare.header_samples == ["NA12878i", "NA12891", "NA12892"]
    header = bare.metadata()["header"]
    dp, gt = header["infos"]["DP"], header["formats"]["GT"]
    assert (dp["Number"], dp["Type"]) == ("1", "Integer")
    assert (gt["Number"], gt["Type"]) == ("1", "String")


def test_fields_are_those_read_in_the_callers_order(vcf, fixtures):
    f = vcf.with_samples(["NA12892"], genotype_fields=["GT", "DP"])
    assert f.genotype_fields is not False
    assert [d["name"] for d in f.genotype_fields] == ["GT", "DP"]
    g = ox.VcfFile(
        fixtures / "sample.vcf.gz", info_fields=["DP", "AC", ("XX", "1", "Float")]
    )
    assert g.info_fields == [
        {"name": "DP", "type": "int", "list": False},
        {"name": "AC", "type": "int", "list": True},
        {"name": "XX", "type": "float", "list": False},
    ]
    assert g.info_fields is not False
    assert [d["name"] for d in g.info_fields] == [
        x.name for x in struct_type(g.schema, "info")
    ]
    every = g.with_samples("*").genotype_fields
    assert every is not False
    assert [d["name"] for d in every] == _declared(vcf, "formats")


@pytest.mark.parametrize(
    "cls, name", [(ox.VcfFile, "sample.vcf.gz"), (ox.BcfFile, "sample.bcf")]
)
def test_fields_round_trip_and_coerce_to_a_list(fixtures, cls, name):
    """The keys a table reads, passed back, give the same table; changing
    ``list`` on a Number=1 key reads it as a list of one."""
    f = cls(fixtures / name, info_fields=True).with_samples("*")
    again = f.with_info_fields(f.info_fields).with_samples(
        "*", genotype_fields=f.genotype_fields
    )
    assert again.schema == f.schema
    assert again.with_regions(REGION).read() == f.with_regions(REGION).read()
    fields = [{**d, "list": True} if d["name"] == "DP" else d for d in f.info_fields]
    t = f.with_info_fields(fields).with_regions(REGION).read()
    assert pa.types.is_list(t.schema.field("info").type["DP"].type)
    dp = [r["DP"] for r in f.with_regions(REGION).read().column("info").to_pylist()]
    assert [r["DP"] for r in t.column("info").to_pylist()] == [[x] for x in dp]


def test_bad_field_selections_say_what_is_accepted(vcf):
    with pytest.raises(TypeError, match=r"\['DP'\]"):
        vcf.with_info_fields("DP")
    with pytest.raises(ValueError, match="a key is a name"):
        vcf.with_info_fields([("XX", "1", "float")])
    assert vcf.with_info_fields(True).info_fields == vcf.info_fields
    assert vcf.with_info_fields(False).info_fields is False
    assert "info" not in vcf.with_info_fields(False).columns
    assert vcf.with_info_fields([{"name": "XX", "type": "str"}]).info_fields == [
        {"name": "XX", "type": "string", "list": False}
    ]


def test_genotypes_match_pysam(vcf, records):
    g = vcf.with_samples("*")
    assert g.samples == vcf.header_samples
    t = g.with_regions(REGION).read()
    gts = [row["GT"] for row in t.column("genotypes").to_pylist()]
    want = [[call(rec.samples[s]["GT"]) for s in vcf.header_samples] for rec in records]
    assert [
        [x["allele"] if x is not None else None for x in per_sample]
        for per_sample in gts
    ] == want
    one = vcf.with_samples(["NA12892"], genotype_fields=["GT", "DP"])
    assert one.samples == ["NA12892"]
    t1 = one.with_regions(REGION).read()
    assert [f.name for f in t1.schema.field("genotypes").type] == [
        "sample_id",
        "GT",
        "DP",
    ]
    assert [row["DP"] for row in t1.column("genotypes").to_pylist()] == [
        [rec.samples["NA12892"]["DP"]] for rec in records
    ]


def test_info_selection_and_projection(fixtures, vcf, records):
    narrow = ox.VcfFile(fixtures / "sample.vcf.gz", info_fields=["AF", "AN"])
    t = narrow.with_regions(REGION).read(columns=["start", "info"])
    assert t.column_names == ["start", "info"]
    assert [f.name for f in struct_type(t.schema, "info")] == ["AF", "AN"]
    assert [r["AN"] for r in t.column("info").to_pylist()] == [
        rec.info["AN"] for rec in records
    ]
    assert (
        vcf.with_info_fields([])
        .with_regions(REGION)
        .read()
        .schema.field("info")
        .type.num_fields
        == 0
    )
    with pytest.raises(ValueError):
        ox.VcfFile(fixtures / "sample.vcf.gz", info_fields=["NOPE"])


def test_header_matches_the_file(vcf, fixtures):
    with gzip.open(fixtures / "sample.vcf.gz", "rt") as f:
        raw = [line.rstrip("\n") for line in f if line.startswith("#")]
    assert vcf.header.strip().splitlines() == raw
    with pysam.VariantFile(str(fixtures / "sample.vcf.gz")) as f:
        d = vcf.metadata()["header"]
        assert d["samples"] == list(f.header.samples)
        assert d["infos"]["AC"]["Number"] == "A"
        assert d["infos"]["AC"]["Type"] == "Integer"
        assert d["formats"]["GT"]["Description"] == "Genotype"
        assert set(d["infos"]) == set(f.header.info.keys())
    # The keys come in file order. pysam's order differs (htslib moves some
    # keys), so the order is read from the text.
    for key, entry in [
        ("INFO", "infos"),
        ("FORMAT", "formats"),
        ("FILTER", "filters"),
        ("contig", "contigs"),
    ]:
        prefix = f"##{key}=<ID="
        ids = [
            line[len(prefix) :].split(",")[0].rstrip(">")
            for line in raw
            if line.startswith(prefix)
        ]
        assert list(d[entry]) == ids


HEADER = """##fileformat=VCFv4.3
##source=first
##INFO=<ID=XI,Number=A,Type=Integer,Description="A, \\"quoted\\" one",Source="me">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FILTER=<ID=q10,Description="Quality below 10">
##ALT=<ID=DEL,Description="Deletion">
##contig=<ID=c,length=100,md5=abc,assembly=hg>
##SAMPLE=<ID=S1,Assay=WGS>
##reference=ref.fa
##source=second
##META=<ID=Assay,Type=String,Number=.,Values=[WGS, WES]>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
"""


def _deep(value):
    """``value`` with every dict as a list of items, so that == checks
    order too."""
    if isinstance(value, dict):
        return [(k, _deep(v)) for k, v in value.items()]
    if isinstance(value, (list, tuple)):
        return type(value)(_deep(v) for v in value)
    return value


def _without_idx(value):
    if isinstance(value, dict):
        return {k: _without_idx(v) for k, v in value.items() if k != "IDX"}
    return value


def test_header_dict(tmp_path):
    p = tmp_path / "h.vcf"
    p.write_text(HEADER + "c\t5\t.\tA\tG\t.\t.\tXI=3\tGT\t0\t1\n")
    expected = {
        "fileformat": "VCFv4.3",
        "contigs": {"c": {"length": 100, "md5": "abc", "assembly": "hg"}},
        "infos": {
            "XI": {
                "Number": "A",
                "Type": "Integer",
                "Description": 'A, "quoted" one',
                "Source": "me",
            }
        },
        "formats": {"GT": {"Number": "1", "Type": "String", "Description": "Genotype"}},
        "filters": {"q10": {"Description": "Quality below 10"}},
        "alts": {"DEL": {"Description": "Deletion"}},
        "samples": ["S1", "S2"],
        # One pair per line, grouped by key where the key first appears.
        "other": [
            ("source", "first"),
            ("source", "second"),
            ("SAMPLE", {"ID": "S1", "Assay": "WGS"}),
            ("reference", "ref.fa"),
            (
                "META",
                {
                    "ID": "Assay",
                    "Type": "String",
                    "Number": ".",
                    "Values": "[WGS, WES]",
                },
            ),
        ],
    }
    got = ox.VcfFile(p).metadata()["header"]
    assert _deep(got) == _deep(expected)
    # A BCF that pysam writes from the same header adds IDX fields and the
    # PASS filter; apart from those, its dict is the same.
    with (
        pysam.VariantFile(str(p)) as src,
        pysam.VariantFile(str(tmp_path / "h.bcf"), "wb", header=src.header) as out,
    ):
        for rec in src:
            out.write(rec)
    bcf = ox.BcfFile(tmp_path / "h.bcf").metadata()["header"]
    assert bcf["infos"]["XI"]["IDX"] == "1"
    assert bcf["filters"].pop("PASS")["Description"] == "All filters passed"
    assert _deep(_without_idx(bcf)) == _deep(expected)


def test_region_strings_and_unknown_lengths(vcf):
    assert vcf.with_regions("1:1-2000000").read() == vcf.with_regions(REGION).read()
    whole = vcf.with_regions("1").read()
    assert whole.num_rows >= vcf.with_regions(REGION).read().num_rows


def test_undeclared_keys_and_catch_all(fixtures):
    other = ox.VcfFile(fixtures / "other.vcf.gz")
    found = {d["name"]: d for d in other.discover_info_fields()}
    assert "XX" in found and "FLAG" in found and "DP" not in found
    assert found["FLAG"]["type"] == "bool", "a key never given a value is a Flag"
    typed = other.with_info_fields(["DP", ("XX", "1", "Float")], undeclared=True)
    t = typed.with_regions("chr1").read()
    assert t.column("info")[0].as_py()["XX"] == pytest.approx(1e-5)
    others = pylist(t.column("info_other"))
    assert dict(others[0]) == {"FLAG": None}
    assert others[1] == []
    s2 = other.with_samples(["s2"], undeclared=True)
    assert s2.samples == ["s2"]
    rows = s2.with_regions("chr1").read().column("genotypes").to_pylist()
    assert rows[0]["other"] == [[("ZZ", "z")]]


def test_whole_file_and_plain_text(vcf, records, fixtures, tmp_path):
    whole = vcf.read()
    with pysam.VariantFile(str(fixtures / "sample.vcf.gz")) as f:
        assert whole.column("start").to_pylist() == [rec.start for rec in f.fetch()]
    assert (
        whole.to_pylist()
        == ox.VcfFile(
            oxio.LocalFile(fixtures / "sample.vcf.gz", window=2000),
            info_fields=True,
            batch_size=7,
        )
        .read()
        .to_pylist()
    )
    plain = tmp_path / "plain.vcf"
    plain.write_bytes(gzip.decompress((fixtures / "sample.vcf.gz").read_bytes()))
    p = ox.VcfFile(plain, info_fields=True)
    assert not p.has_index
    assert p.header == vcf.header
    assert p.contigs[0][0] == "chr10" and dict(p.contigs)["chr10"] == 135534747
    assert p.read().to_pylist() == whole.to_pylist()
    assert (
        ox.VcfFile(oxio.LocalFile(plain, window=333), info_fields=True)
        .with_samples("*")
        .read()
        .to_pylist()
        == vcf.with_samples("*").read().to_pylist()
    )
    # Without an index, the contigs are the header's, which has no "1". The
    # list is not complete, so the file is scanned for the records on "1".
    with pytest.warns(UserWarning, match="no index"):
        got = p.with_regions(REGION).read()
    assert got.num_rows > 0
    assert got.to_pylist() == vcf.with_regions(REGION).read().to_pylist()
    with pytest.raises(ValueError):
        p.with_regions(ox.unplaced())


def test_gt_index_past_alt_is_kept(tmp_path):
    header = '##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n'
    ok = tmp_path / "past.vcf"
    ok.write_text(header + "c\t5\t.\tA\tG\t.\t.\t.\tGT\t0/7\n")
    t = ox.VcfFile(ok).with_samples("*").read()
    assert t.column("genotypes").to_pylist()[0]["GT"][0]["allele"] == [0, 7], (
        "kept as written"
    )
    big = tmp_path / "big.vcf"
    big.write_text(header + "c\t5\t.\tA\tG\t.\t.\t.\tGT\t0/3000000000\n")
    with pytest.raises(ValueError, match="does not fit Int32"):
        ox.VcfFile(big).with_samples("*").read()


def test_catch_alls_keep_the_source_text(tmp_path):
    """Undeclared INFO and FORMAT values are the
    source text, not numbers rendered back."""
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n"
        '##INFO=<ID=XF,Number=1,Type=Float,Description="x">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=XQ,Number=1,Type=Float,Description="x">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n"
    )
    p = tmp_path / "raw.vcf"
    p.write_text(
        header + "c\t5\t.\tA\tG\t.\t.\tXF=1.50;FLAGGY\tGT:XQ\t0/1:2.50\t0/0:.\n"
    )
    t = (
        ox.VcfFile(p)
        .with_info_fields([], undeclared=True)
        .with_samples("*", genotype_fields=["GT"], undeclared=True)
        .read()
    )
    assert t.column("info_other").to_pylist()[0] == [("XF", "1.50"), ("FLAGGY", None)]
    assert t.column("genotypes").to_pylist()[0]["other"] == [[("XQ", "2.50")], []]


def test_list_lengths_kept_as_written(tmp_path):
    """A list whose length differs from its Number is kept
    as written, as an allele index past len(alt) is."""
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n"
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="x">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    p = tmp_path / "counts.vcf"
    p.write_text(header + "c\t5\t.\tA\tG\t.\t.\tAC=1,2,3\n")
    t = ox.VcfFile(p, info_fields=True).read()
    assert t.column("alt").to_pylist() == [["G"]]
    assert t.column("info").to_pylist()[0]["AC"] == [1, 2, 3]


@pytest.mark.parametrize("other", [False, True])
def test_genotype_layouts_hold_the_same_data(tmp_path, other):
    """Four layouts, one set of values."""
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\n"
    )
    p = tmp_path / "layouts.vcf"
    p.write_text(
        header
        + "c\t5\t.\tA\tG\t.\t.\t.\tGT:DP:XZ\t0|1:12:a\t1/1:.\nc\t9\t.\tC\tT\t.\t.\t.\tGT:DP\t./.:3\t0/0:4\n"
    )
    read = lambda layout: (
        ox.VcfFile(p)
        .with_samples(
            "*",
            genotype_fields=["GT", "DP"],
            genotype_layout=layout,
            undeclared=other,
        )
        .read()
    )
    field, sample = read("field"), read("sample")
    field_struct, sample_struct = read("field_struct"), read("sample_struct")
    assert "genotypes" in field.column_names and "samples" in sample.column_names
    keys = ["GT", "DP"] + (["other"] if other else [])
    # The canonical form, as (record, sample, key) -> value.
    want = {}
    for r, g in enumerate(field.column("genotypes").to_pylist()):
        for s, name in enumerate(g["sample_id"]):
            for k in keys:
                want[(r, name, k)] = g[k][s]
    got_sample = {
        (r, smp["sample_id"], k): smp[k]
        for r, row in enumerate(sample.column("samples").to_pylist())
        for smp in row
        for k in keys
    }
    got_fs = {
        (r, name, k): g[k][name]
        for r, g in enumerate(field_struct.column("genotypes").to_pylist())
        for k in keys
        for name in ("NA1", "NA2")
    }
    got_ss = {
        (r, name, k): row[name][k]
        for r, row in enumerate(sample_struct.column("samples").to_pylist())
        for name in ("NA1", "NA2")
        for k in keys
    }
    assert got_sample == want and got_fs == want and got_ss == want
    assert [f.name for f in struct_type(sample_struct.schema, "samples")] == [
        "NA1",
        "NA2",
    ]


def test_selections(tmp_path):
    """A catch-all takes "*", a list or an exclusion, and so
    do the declared fields and the samples."""
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n"
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="x">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="x">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
    )
    p = tmp_path / "sel.vcf"
    p.write_text(
        header
        + "c\t5\t.\tA\tG\t.\t.\tDP=3;AF=0.5;CSQ=long|text;XX=1;YY\tGT:ZZ\t0/1:a\t1/1:b\t0/0:c\n"
    )
    keys = lambda t: [k for k, _ in t.column("info_other").to_pylist()[0]]
    assert keys(ox.VcfFile(p).with_info_fields(["DP"], undeclared="*").read()) == [
        "AF",
        "CSQ",
        "XX",
        "YY",
    ]
    assert keys(
        ox.VcfFile(p).with_info_fields(["DP"], undeclared=["XX", "AF"]).read()
    ) == [
        "AF",
        "XX",
    ]
    assert keys(
        ox.VcfFile(p).with_info_fields(["DP"], undeclared={"exclude": ["CSQ"]}).read()
    ) == ["AF", "XX", "YY"]
    t = ox.VcfFile(p, info_fields={"exclude": ["AF"]}).read()
    assert [f.name for f in struct_type(t.schema, "info")] == ["DP"]
    g = (
        ox.VcfFile(p)
        .with_samples({"exclude": ["B"]}, undeclared=["ZZ"])
        .read()
        .column("genotypes")
        .to_pylist()[0]
    )
    assert g["sample_id"] == ["A", "C"] and g["other"] == [[("ZZ", "a")], [("ZZ", "c")]]


@pytest.mark.parametrize(
    "cls, name", [(ox.VcfFile, "sample.vcf.gz"), (ox.BcfFile, "sample.bcf")]
)
@pytest.mark.parametrize("layout", ["field", "sample", "field_struct", "sample_struct"])
def test_a_list_of_samples_gives_them_in_its_order(fixtures, cls, name, layout):
    """A list of names gives the samples in the caller's order in every
    layout, each with its own values; the other selections keep header
    order."""
    f = cls(fixtures / name)
    header = f.header_samples
    picked = [header[2], header[0]]
    opts = {"undeclared": True, "genotype_layout": layout}
    column = "samples" if layout.startswith("sample") else "genotypes"
    full = f.with_samples("*", **opts).with_regions(REGION).read().column(column)
    out = f.with_samples(picked, **opts)
    assert out.samples == picked
    got = out.with_regions(REGION).read().column(column)

    def by_sample(rows):
        """Each row's values as {sample: {key: value}}."""
        result = []
        for row in rows.to_pylist():
            if layout == "field":
                names = row["sample_id"]
                keys = [k for k in row if k != "sample_id"]
                result.append(
                    {s: {k: row[k][i] for k in keys} for i, s in enumerate(names)}
                )
            elif layout == "sample":
                result.append(
                    {
                        x["sample_id"]: {k: v for k, v in x.items() if k != "sample_id"}
                        for x in row
                    }
                )
            elif layout == "sample_struct":
                result.append(row)
            else:
                result.append(
                    {s: {k: row[k][s] for k in row} for s in next(iter(row.values()))}
                )
        return result

    if layout == "field":
        assert got.to_pylist()[0]["sample_id"] == picked
    elif layout == "sample":
        assert [x["sample_id"] for x in got.to_pylist()[0]] == picked
    elif layout == "sample_struct":
        assert [fld.name for fld in got.type] == picked
    else:
        assert [fld.name for fld in got.type[0].type] == picked
    want = [{s: row[s] for s in picked} for row in by_sample(full)]
    assert by_sample(got) == want

    assert f.with_samples({"exclude": [header[1]]}).samples == [header[0], header[2]]
    with pytest.raises(ValueError, match="more than once"):
        f.with_samples([header[0], header[0]])


def test_a_declaration_corrects_a_wrong_header(tmp_path):
    """The header gets AF's Number, N's Type and S's Number wrong, and the
    FORMAT key DP's Type. Reading with the header fails; declaring the keys
    reads them as declared."""
    path = tmp_path / "wrong.vcf"
    path.write_text(
        "##fileformat=VCFv4.3\n"
        "##contig=<ID=1,length=1000>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="x">\n'
        '##INFO=<ID=N,Number=1,Type=Integer,Description="x">\n'
        '##INFO=<ID=S,Number=1,Type=Integer,Description="x">\n'
        '##INFO=<ID=F,Number=0,Type=Flag,Description="x">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="x">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\n"
        "1\t10\t.\tA\tG\t.\t.\tAF=0.5;N=2;S=3;F\tDP\t2.5\n"
        "1\t20\t.\tA\tG\t.\t.\tAF=0.25;N=1.5;S=4,5\tDP\t3\n"
    )
    with pytest.raises(ValueError):
        ox.VcfFile(path, index=False, info_fields=True, samples="*").read()
    f = ox.VcfFile(
        path,
        index=False,
        info_fields=[
            {"name": "AF", "type": float},
            {"name": "N", "type": float},
            {"name": "S", "type": int, "list": True},
            "F",
        ],
        samples="*",
        genotype_fields=[{"name": "DP", "type": float}],
    )
    t = f.read()
    assert t.column("info").to_pylist() == [
        {"AF": 0.5, "N": 2.0, "S": [3], "F": True},
        {"AF": 0.25, "N": 1.5, "S": [4, 5], "F": False},
    ]
    assert [g["DP"] for g in t.column("genotypes").to_pylist()] == [[2.5], [3.0]]
