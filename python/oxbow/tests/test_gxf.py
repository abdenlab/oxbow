"""GffFile and GtfFile against the raw lines pysam's tabix reader returns."""

import pyarrow as pa
import pysam
import pytest
from _arrow import struct_type

import oxbow as ox
from oxbow import io as oxio


def gff_lines(path, chrom):
    with pysam.TabixFile(str(path)) as f:
        out = []
        for line in f.fetch(chrom):
            fields = line.split("\t")
            attrs = dict(kv.split("=", 1) for kv in fields[8].split(";") if kv)
            out.append((fields, attrs))
        return out


def gtf_lines(path, chrom):
    with pysam.TabixFile(str(path)) as f:
        out = []
        for line in f.fetch(chrom):
            fields = line.split("\t")
            attrs = {}
            for kv in fields[8].strip().rstrip(";").split(";"):
                key, _, value = kv.strip().partition(" ")
                attrs[key] = value.strip('"')
            out.append((fields, attrs))
        return out


def test_gff3_matches_lines(fixtures):
    lines = gff_lines(fixtures / "sample.sorted.gff.gz", "chr1")
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz").with_attributes(
        ["gene_name", "gene_type"], undeclared=True
    )
    t = gff.with_regions("chr1").read()
    assert t.num_rows == len(lines) > 0
    rows = t.to_pylist()
    assert [
        (r["chrom"], r["start"], r["end"], r["type"], r["strand"], r["source"])
        for r in rows
    ] == [(f[0], int(f[3]) - 1, int(f[4]), f[2], f[6], f[1]) for f, _ in lines]
    assert [r["id"] for r in rows] == [a.get("ID") for _, a in lines]
    assert [r["parent_ids"] for r in rows] == [
        a["Parent"].split(",") if "Parent" in a else [] for _, a in lines
    ]
    assert [r["attributes"]["gene_name"] for r in rows] == [
        a["gene_name"] for _, a in lines
    ]
    for r, (_, a) in zip(rows, lines):
        other: dict[str, list[str]] = {}
        for p in r["attributes_other"]:
            other.setdefault(p["key"], []).append(p["value"])
        assert not {"ID", "Parent", "gene_name", "gene_type"} & set(other)
        assert other == {
            k: v.split(",")
            for k, v in a.items()
            if k not in {"ID", "Parent", "gene_name", "gene_type"}
        }


def test_gtf_matches_lines(fixtures):
    lines = gtf_lines(fixtures / "sample.sorted.gtf.gz", "chr1")
    gtf = ox.GtfFile(fixtures / "sample.sorted.gtf.gz", attributes=["gene_name"])
    t = gtf.with_regions("chr1").read()
    assert t.num_rows == len(lines) > 0
    rows = t.to_pylist()
    assert [(r["start"], r["end"], r["type"]) for r in rows] == [
        (int(f[3]) - 1, int(f[4]), f[2]) for f, _ in lines
    ]
    assert [r["attributes"]["gene_name"] for r in rows] == [
        a["gene_name"] for _, a in lines
    ]
    assert "attributes_other" not in t.column_names


def test_discovery_and_with_attributes(fixtures):
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz")
    assert gff.attributes is False
    found = gff.discover_attributes()
    keys = [d["name"] for d in found]
    assert all(d["type"] == "string" for d in found)
    assert "gene_id" in keys and "gene_name" in keys
    assert "ID" not in keys and "Parent" not in keys
    typed = gff.with_attributes()
    assert typed.attributes == found
    assert [f.name for f in struct_type(typed.schema, "attributes")] == keys
    for f, d in zip(struct_type(typed.schema, "attributes"), found):
        # FieldDecl makes "list" optional; a discovered declaration has it.
        assert pa.types.is_list(f.type) == d["list"]  # pyright: ignore[reportTypedDictNotRequiredAccess]
    typed.with_regions("chr1").read()
    assert "attributes" not in gff.columns, "no declared keys, no attributes column"
    some = gff.with_attributes(["gene_id"], undeclared=True)
    assert some.with_regions("chr1").read(
        columns=["start", "attributes"]
    ).column_names == [
        "start",
        "attributes",
    ]
    with pytest.raises(ValueError, match="undeclared="):
        # attributes="*" is wrong on purpose: checks the error.
        ox.GffFile(fixtures / "sample.sorted.gff.gz", attributes="*")  # pyright: ignore[reportArgumentType]


def test_header(fixtures):
    h = ox.GtfFile(fixtures / "sample.sorted.gtf.gz").metadata()["index"]
    assert h["format"] == "generic" and h["zero_based"] is False
    assert (h["chrom_column"], h["start_column"], h["end_column"]) == (1, 4, 5)


def test_whole_file_and_plain_text(fixtures, tmp_path):
    import gzip

    gtf = ox.GtfFile(fixtures / "sample.sorted.gtf.gz", attributes=["gene_name"])
    whole = gtf.read()
    with pysam.TabixFile(str(fixtures / "sample.sorted.gtf.gz")) as f:
        assert whole.num_rows == sum(1 for c in f.contigs for _ in f.fetch(c))
    plain = tmp_path / "plain.gtf"
    plain.write_bytes(gzip.decompress((fixtures / "sample.sorted.gtf.gz").read_bytes()))
    p = ox.GtfFile(oxio.LocalFile(plain, window=700), attributes=["gene_name"])
    assert not p.has_index and "index" not in p.metadata()
    assert p.read().to_pylist() == whole.to_pylist()
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz", attributes=["gene_name"])
    text = gzip.decompress((fixtures / "sample.sorted.gff.gz").read_bytes())
    with_fasta = tmp_path / "with_fasta.gff3"
    with_fasta.write_bytes(text + b"##FASTA\n>chr1\nACGT\n")
    assert (
        ox.GffFile(with_fasta, attributes=["gene_name"]).read().to_pylist()
        == gff.read().to_pylist()
    )


def test_directives(fixtures):
    """The directives before the first feature, in order."""
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz")
    # pysam's stubs require mode and index, which pysam defaults.
    with pysam.BGZFile(str(fixtures / "sample.sorted.gff.gz")) as f:  # pyright: ignore[reportCallIssue]
        lines = []
        for raw in f:
            line = raw.decode().rstrip("\n")
            if line and not line.startswith("#"):
                break
            if (line.startswith("##") and line != "###") or line.startswith("#!"):
                lines.append(line)
    assert gff.metadata()["header"]["directives"] == lines
    assert not hasattr(gff, "header")


def test_directives_of_a_written_file(tmp_path):
    text = (
        "##gff-version 3\n# a comment\n#!genome-build GRCh38\n###\n##sequence-region c1 1 100\n"
        "c1\t.\tgene\t1\t2\t.\t+\t.\tID=a\n##late 1\n"
    )
    plain = tmp_path / "d.gff3"
    plain.write_text(text)
    gz = tmp_path / "d.gff3.gz"
    pysam.tabix_compress(str(plain), str(gz))
    want = ["##gff-version 3", "#!genome-build GRCh38", "##sequence-region c1 1 100"]
    assert ox.GffFile(plain).metadata()["header"]["directives"] == want
    assert ox.GffFile(gz).metadata()["header"]["directives"] == want


def test_attribute_catch_all_selections(fixtures):
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz").with_attributes(
        False, undeclared=["gene_name"]
    )
    rows = gff.with_regions("chr1").read().column("attributes_other").to_pylist()
    assert rows and all(p["key"] == "gene_name" for r in rows for p in r)
    rest = (
        ox.GffFile(fixtures / "sample.sorted.gff.gz")
        .with_attributes(False, undeclared={"exclude": ["gene_name"]})
        .with_regions("chr1")
        .read()
    )
    assert all(
        p["key"] != "gene_name"
        for r in rest.column("attributes_other").to_pylist()
        for p in r
    )
