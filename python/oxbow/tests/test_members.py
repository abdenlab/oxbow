"""The members of every reader, and of each format (contract section 1)."""

import pickle
import shutil
import warnings

import pytest
from _catalog import CASES, ids

import oxbow as ox

COMMON = ["schema", "columns", "contigs", "has_index", "batch_size", "metadata"]
REMOVED = [
    "info",
    "unmapped_count",
    "total_summary",
    "reduction",
    "record_count",
]


def _readers(fixtures):
    """One reader of each catalog case, a BbiZoom and a partition."""
    out = {case.id: case.make(fixtures) for case in CASES}
    out["bigwig-zoom"] = out["bigwig"].zoom(0)
    out["bigbed-zoom"] = out["bigbed"].zoom(0)
    out["bam-partition"] = out["bam"].with_partitions(2).partition(0)
    return out


@pytest.fixture(scope="module")
def readers(fixtures):
    return _readers(fixtures)


def test_every_reader_has_the_common_members(readers):
    for name, reader in readers.items():
        for member in COMMON:
            assert hasattr(reader, member), (name, member)
        for member in REMOVED:
            assert not hasattr(reader, member), (name, member)
        assert isinstance(reader.has_index, bool), name


def test_has_index(readers):
    for name in ["bigwig", "bigbed", "bigwig-zoom", "bigbed-zoom"]:
        assert readers[name].has_index is True, name
    assert readers["fastq"].has_index is False
    assert readers["bam-partition"].has_index == readers["bam"].has_index
    assert readers["bam-noindex"].has_index is False


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_format_members(fixtures, case):
    reader = case.make(fixtures)
    cls = type(reader)
    alignment = (ox.SamFile, ox.BamFile, ox.CramFile)
    variant = (ox.VcfFile, ox.BcfFile)
    bbi = (ox.BigWigFile, ox.BigBedFile)
    assert hasattr(reader, "header") == issubclass(cls, alignment + variant)
    if hasattr(reader, "header"):
        assert isinstance(reader.header, str)
    assert hasattr(reader, "header_samples") == issubclass(cls, variant)
    assert hasattr(reader, "samples") == issubclass(cls, variant)
    assert hasattr(reader, "unplaced") == issubclass(cls, alignment)
    assert hasattr(reader, "kind") == issubclass(cls, bbi)
    assert hasattr(reader, "zoom_levels") == issubclass(cls, bbi)
    if issubclass(cls, bbi):
        assert all(isinstance(r, int) for r in reader.zoom_levels)
        assert reader.zoom(0).zoom_levels == reader.zoom_levels
        assert reader.zoom(0).kind == reader.kind


def test_an_unindexed_cram_refuses_and_a_bam_warns(fixtures, tmp_path):
    cram_dir = fixtures / "cram"
    cram = ox.CramFile(cram_dir / "reads-unsorted.cram", reference=cram_dir / "ref.fa")
    assert not cram.has_index
    # CRAM refuses a region without its index, with no warning.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(ValueError, match="no CRAM index"):
            cram.with_regions(("c1", 0, 100))
    bam = ox.BamFile(fixtures / "sample.bam", index=False)
    with pytest.warns(UserWarning, match="no index"):
        bam.with_regions(("chr1", 0, 100))


def test_fasta_companion_checks_without_info(fixtures, tmp_path):
    with pytest.raises(ValueError, match="a .gzi is read only"):
        ox.FastaFile(fixtures / "slices.fa", gzi=fixtures / "slices.fa.fai")
    for f in ["ref.fa.gz", "ref.fa.gz.fai"]:
        shutil.copy(fixtures / "cram" / f, tmp_path / f)
    gz = ox.FastaFile(tmp_path / "ref.fa.gz")
    with pytest.raises(ValueError, match="gzi"):
        gz.sequence(("c1", 0, 10))
    copy = pickle.loads(pickle.dumps(gz))
    with pytest.raises(ValueError, match="gzi"):
        copy.sequence(("c1", 0, 10))


@pytest.mark.parametrize("case_id", ["vcf", "bcf"])
def test_header_defs_are_declarations(fixtures, case_id):
    """The header's (key, Number, Type) lists can be passed back to the
    builders, and give the same columns as "*"."""
    case = next(c for c in CASES if c.id == case_id)
    reader = case.make(fixtures)
    infos = reader.header_info_defs
    assert infos and all(isinstance(t, tuple) and len(t) == 3 for t in infos)
    assert [k for k, _, _ in infos] == list(reader.metadata()["header"]["infos"])
    assert reader.with_info_fields(infos).schema == reader.with_info_fields("*").schema
    formats = reader.header_format_defs
    assert [k for k, _, _ in formats] == list(reader.metadata()["header"]["formats"])
    assert (
        reader.with_samples("*", genotype_fields=formats).schema
        == reader.with_samples("*", genotype_fields="*").schema
    )


def test_auto_sql_is_the_file_text(fixtures):
    bb = ox.BigBedFile(fixtures / "sample.bb")
    assert bb.auto_sql == bb.metadata()["header"]["auto_sql"]
    assert bb.auto_sql.startswith("table bed")
    assert ox.BigWigFile(fixtures / "sample.bw").auto_sql is None
    assert bb.zoom(0).auto_sql == bb.auto_sql
