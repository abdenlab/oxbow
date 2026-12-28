"""metadata(): the file's metadata, by where the file keeps it (contract
section 1): a parsed "header" and what the index records, "index", each
where the file has one."""

import inspect
import pathlib
import re
from dataclasses import dataclass

import pytest
from _catalog import CASES, ids
from numpydoc.docscrape import get_doc_object

import oxbow as ox

TABIX_KEYS = {
    "format",
    "zero_based",
    "chrom_column",
    "start_column",
    "end_column",
    "comment_prefix",
    "skip_lines",
}


def test_metadata_by_where_the_file_keeps_it(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    # A BAI's one fact is its unplaced count, whose home is bam.unplaced.
    assert set(bam.metadata()) == {"header"}
    assert bam.unplaced is not None
    assert isinstance(bam.header, str)
    assert ox.BamFile(fixtures / "sample.bam", index=False).metadata().keys() == {
        "header"
    }
    bed = ox.BedFile(fixtures / "sample.bed.gz")
    assert set(bed.metadata()) == {"index"} and not hasattr(bed, "header")
    assert set(bed.metadata()["index"]) == TABIX_KEYS | {"unplaced"}
    assert ox.FastqFile(fixtures / "sample.fastq.gz").metadata() == {}
    for f in [bam, ox.VcfFile(fixtures / "sample.vcf.gz")]:
        assert not hasattr(f, "header_dict")


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_metadata_has_only_header_and_index(fixtures, case):
    assert set(case.make(fixtures).metadata()) <= {"header", "index"}


def test_an_indexed_file_gives_what_its_index_records(fixtures):
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz").metadata()["index"]
    assert set(vcf) == TABIX_KEYS | {"unplaced"} and vcf["format"] == "vcf"
    # The SAM count's home is sam.unplaced, so only the tabix header is here.
    sam = ox.SamFile(fixtures / "sample.sam.gz")
    assert set(sam.metadata()["index"]) == TABIX_KEYS
    assert sam.metadata()["index"]["format"] == "sam"
    # A CSI without a tabix header records the unplaced count alone.
    bcf = ox.BcfFile(fixtures / "sample.bcf").metadata()["index"]
    assert set(bcf) == {"unplaced"} and isinstance(bcf["unplaced"], int)
    fai = ox.FastaFile(fixtures / "slices.fa").metadata()["index"]
    assert set(fai["chrA"]) == {"length", "offset", "line_bases", "line_width"}


@pytest.mark.parametrize(
    "cls, name",
    [
        (ox.VcfFile, "sample.vcf.gz"),
        (ox.BcfFile, "sample.bcf"),
        (ox.SamFile, "sample.sam.gz"),
        (ox.BedFile, "sample.bed.gz"),
        (ox.GffFile, "sample.sorted.gff.gz"),
        (ox.BamFile, "sample.bam"),
    ],
)
def test_no_index_gives_no_index_entry(fixtures, cls, name):
    assert "index" not in cls(fixtures / name, index=False).metadata()


def test_cram_gives_no_index_entry(fixtures):
    cram = ox.CramFile(
        fixtures / "cram" / "reads.cram", reference=fixtures / "cram" / "ref.fa"
    )
    assert cram.has_index and "index" not in cram.metadata()


def test_structured_results_keep_their_python_shapes(fixtures):
    # The binding builds dicts and lists itself; their key order,
    # their types and lists (not tuples) are as they were through JSON.
    h = ox.BigWigFile(fixtures / "sample.bw").metadata()["header"]
    assert list(h) == [
        "kind",
        "version",
        "field_count",
        "defined_field_count",
        "uncompress_buf_size",
        "full_data_offset",
        "full_index_offset",
        "zoom_levels",
        "total_summary",
        "auto_sql",
        "chrom_count",
    ]
    assert isinstance(h["zoom_levels"], list)
    for z in h["zoom_levels"]:
        assert list(z) == ["reduction", "data_offset", "index_offset", "record_count"]
    total = h["total_summary"]
    assert isinstance(total["bases_covered"], int)
    assert all(
        isinstance(total[k], float) for k in ["min", "max", "sum", "sum_squares"]
    )
    index = ox.BedFile(fixtures / "sample.bed.gz").metadata()["index"]
    assert list(index) == [
        "format",
        "zero_based",
        "chrom_column",
        "start_column",
        "end_column",
        "comment_prefix",
        "skip_lines",
        "unplaced",
    ]
    assert index["comment_prefix"] == "#"
    bam = ox.BamFile(fixtures / "sample.bam")
    contigs = bam._facts()["contigs"]
    assert isinstance(contigs, list) and all(isinstance(c, list) for c in contigs)
    part = bam.with_regions(bam.contigs[0][0]).partition(0)._partition
    assert isinstance(part.parts, list)
    assert all(isinstance(p, (dict, str)) for p in part.parts)


# The table of keys in docs/python-api.md (section 1, "Reference: the keys of
# metadata()"), and the Metadata paragraph of each class docstring,
# are checked against the real keys here.
CONTRACT = pathlib.Path(__file__).parents[3] / "docs" / "python-api.md"


@dataclass(frozen=True)
class _Entry:
    """One cell of the table: the documented keys of one entry."""

    keys: frozenset[str]
    absent: bool
    # The keys are each present when the file has them (the SAM line types).
    when_present: bool
    # The entry has one item per sequence, whose keys are ``keys``.
    by_name: bool


def _entry(cell: str) -> _Entry:
    return _Entry(
        keys=frozenset(re.findall(r"`([A-Za-z_]\w*)`", cell)),
        absent=cell == "absent",
        when_present="each when" in cell,
        by_name="by name" in cell,
    )


def _documented() -> dict[str, tuple[_Entry, _Entry]]:
    text = CONTRACT.read_text()
    section = text.split("### Reference: the keys of metadata()", 1)[1]
    section = section.split("\n#", 1)[0]
    rows = {}
    for line in section.splitlines():
        if not line.startswith("| `"):
            continue
        reader, header, index = (c.strip() for c in line.strip().strip("|").split("|"))
        rows[reader.strip("`")] = (_entry(header), _entry(index))
    return rows


DOCUMENTED = _documented()


def _check(actual: dict, name: str, documented: _Entry, path: str) -> None:
    where = f"{path} {name}"
    if documented.absent:
        assert name not in actual, f"{where} is documented as absent"
        return
    assert name in actual, f"{where} is documented but absent"
    value = actual[name]
    assert isinstance(value, dict) and value, f"{where} is empty"
    if documented.by_name:
        for item, keys in value.items():
            assert set(keys) == documented.keys, f"{where}[{item!r}]"
    elif documented.when_present:
        assert set(value) <= documented.keys, where
    else:
        assert set(value) == documented.keys, where


def _readers(fixtures, case):
    """The case's reader, its zoom level if it has one, and the same reader
    with ``index=False`` where the class takes an index."""
    reader = case.make(fixtures)
    yield reader, False
    if isinstance(reader, (ox.BigWigFile, ox.BigBedFile)) and reader.zoom_levels:
        yield reader.zoom(0), False
    if "index" in inspect.signature(type(reader)).parameters:
        yield case.make(fixtures, index=False), True


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_documented_metadata_keys(fixtures, case):
    for reader, without_index in _readers(fixtures, case):
        name = type(reader).__name__
        assert name in DOCUMENTED, f"{name} has no row in the contract's table"
        header, index = DOCUMENTED[name]
        actual = reader.metadata()
        assert set(actual) <= {"header", "index"}
        _check(actual, "header", header, case.path)
        if without_index:
            assert "index" not in actual, f"{case.path} index=False"
        else:
            _check(actual, "index", index, case.path)
    if case.path == "sample.bam":
        assert {"HD", "SQ"} <= set(case.make(fixtures).metadata()["header"])


def test_every_reader_has_a_row(fixtures):
    # A new reader in the catalog fails here until its row is written.
    in_catalog = {type(case.make(fixtures)).__name__ for case in CASES}
    assert set(DOCUMENTED) == in_catalog | {"BbiZoom"}


def _metadata_paragraph(cls: type) -> str:
    notes = "\n".join(get_doc_object(cls)["Notes"])
    paragraphs = [" ".join(p.split()) for p in notes.split("\n\n")]
    found = [p for p in paragraphs if p.startswith(":meth:`metadata`")]
    assert len(found) == 1, f"{cls.__name__} has {len(found)} Metadata paragraphs"
    return found[0]


@pytest.mark.parametrize("name", sorted(DOCUMENTED))
def test_metadata_paragraph_names_the_documented_keys(name):
    header, index = DOCUMENTED[name]
    paragraph = _metadata_paragraph(getattr(ox, name))
    named = set(re.findall(r"``([A-Za-z_]\w*)``", paragraph))
    assert named == header.keys | index.keys, paragraph


def test_a_full_sam_header_gives_every_documented_key(tmp_path):
    # No catalog file has all five kinds of header line (none has @CO), so
    # test_documented_metadata_keys checks only a subset of the documented
    # SAM keys. This header has one line of each kind, and must give
    # exactly the documented keys, with the types the contract gives them.
    path = tmp_path / "full.sam"
    path.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:c1\tLN:100\n"
        "@RG\tID:g1\tSM:s1\n"
        "@PG\tID:p1\tPN:test\n"
        "@CO\ta comment\n"
        "r1\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
    )
    header, _ = DOCUMENTED["SamFile"]
    actual = ox.SamFile(path).metadata()["header"]
    assert set(actual) == header.keys
    assert isinstance(actual["HD"], dict)
    for key in ("SQ", "RG", "PG"):
        assert all(isinstance(line, dict) for line in actual[key]), key
    assert actual["CO"] == ["a comment"]


def test_bam_and_cram_document_the_sam_header_keys():
    # BAM and CRAM carry a SAM header, so the test above covers their rows.
    sam = DOCUMENTED["SamFile"][0]
    assert DOCUMENTED["BamFile"][0] == sam
    assert DOCUMENTED["CramFile"][0] == sam
