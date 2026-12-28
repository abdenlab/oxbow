"""Checks that an empty or header-only file of each text format, plain,
gzipped or bgzipped, opens and reads as an empty table with the reader's
schema."""

import gzip

import pytest
from _catalog import CASES

_CASES = {c.id: c for c in CASES}

# Header-only content for the formats that have a header.
HEADERS = {
    "vcf": "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    "sam": "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n",
    "gff": "##gff-version 3\n",
}
SUFFIXES = {
    "bed": ".bed",
    "gff": ".gff",
    "gtf": ".gtf",
    "interval": ".bed",
    "sam": ".sam",
    "vcf": ".vcf",
    "fasta": ".fa",
    "fastq": ".fastq",
}


def _params():
    for fmt in SUFFIXES:
        # A VCF must have a header, so a 0-byte VCF is not a VCF file.
        kinds = (["empty"] if fmt != "vcf" else []) + (
            ["header"] if fmt in HEADERS else []
        )
        for kind in kinds:
            for comp in ("plain", "gzip", "bgzf"):
                yield pytest.param(fmt, kind, comp, id=f"{fmt}-{kind}-{comp}")


PARAMS = list(_params())


def _write(tmp_path, fmt, kind, comp):
    """Write the input file in ``tmp_path`` and return its path."""
    text = HEADERS[fmt] if kind == "header" else ""
    path = tmp_path / f"{kind}{SUFFIXES[fmt]}"
    if comp == "plain":
        path.write_text(text)
        return path
    gz = path.with_name(path.name + ".gz")
    if comp == "gzip":
        gz.write_bytes(gzip.compress(text.encode()))
    else:
        pysam = pytest.importorskip("pysam")
        path.write_text(text)
        pysam.tabix_compress(str(path), str(gz), force=True)
    return gz


def _open(fixtures, tmp_path, fmt, kind, comp):
    return _CASES[fmt].make(fixtures, source=_write(tmp_path, fmt, kind, comp))


@pytest.mark.parametrize("fmt, kind, comp", PARAMS)
def test_read_and_scan_are_empty(fixtures, tmp_path, fmt, kind, comp):
    reader = _open(fixtures, tmp_path, fmt, kind, comp)
    # The same reader setup on a non-empty file gives the same columns.
    assert reader.schema.names == _CASES[fmt].make(fixtures).schema.names
    table = reader.read()
    assert table.num_rows == 0
    assert table.schema.equals(reader.schema)
    batches = reader.scan()
    assert batches.schema.equals(reader.schema)
    assert sum(b.num_rows for b in batches) == 0


@pytest.mark.parametrize("fmt, kind, comp", PARAMS)
def test_to_polars_is_empty(fixtures, tmp_path, fmt, kind, comp):
    pytest.importorskip("polars")
    reader = _open(fixtures, tmp_path, fmt, kind, comp)
    df = reader.to_polars()
    assert df.height == 0
    assert df.columns == reader.schema.names


@pytest.mark.parametrize("comp", ["plain", "gzip", "bgzf"])
def test_zero_byte_vcf_is_refused(fixtures, tmp_path, comp):
    path = _write(tmp_path, "vcf", "empty", comp)
    with pytest.raises(ValueError, match="#CHROM"):
        _CASES["vcf"].make(fixtures, source=path)


def test_a_vcf_without_its_chrom_line_is_refused(fixtures, tmp_path):
    # The file ends inside its header: bad data, not an I/O failure.
    path = tmp_path / "meta.vcf"
    path.write_text("##fileformat=VCFv4.2\n")
    with pytest.raises(ValueError, match="#CHROM") as info:
        _CASES["vcf"].make(fixtures, source=path)
    assert not isinstance(info.value, OSError)
