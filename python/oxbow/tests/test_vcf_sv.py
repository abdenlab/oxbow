"""Checks that VCF and BCF region reads return every structural-variant and
reference-block record whose span, as given by the `end` column, overlaps the
window, with and without an index."""

import shutil

import pytest

import oxbow as ox

FIXTURES = ["sv-43.vcf.gz", "sv-45.vcf.gz"]

# The `end` column computed by hand from the fixture text: start is POS - 1,
# and end is the exclusive 0-based end of the longest of REF, INFO END,
# POS + |SVLEN| for a symbolic allele that spans the reference, and
# start + LEN over every sample for a <*> or <NON_REF> block.
EXPECTED_SPANS = {
    # TGC -> T: REF length 3.
    "delseq": (1, 4),
    # POS 2, <DEL>, SVLEN=2: the padding base plus 2 deleted bases.
    "delsym": (1, 4),
    # POS 2, <DEL>, END=4.
    "delold": (1, 4),
    # POS 5, <DUP>, SVLEN=3: the padding base plus 3 duplicated bases.
    "dup": (4, 8),
    # An insertion covers only its padding base, whatever its SVLEN.
    "ins": (13, 14),
    "bnd": (19, 20),
    # POS 4370, <*>, sample LEN 14 and 9: the larger one wins.
    "block": (4369, 4383),
    # POS 5000, <NON_REF>, END=5010.
    "blockold": (4999, 5010),
}

# The windows fall at the start, the middle and the end of the long records
# (dup, block, blockold), and just past their ends. Some overlap a record
# only through its SVLEN or LEN.
WINDOWS = [
    (0, 10_000),
    (2, 3),  # delsym through SVLEN
    (4, 5),  # dup through its REF base
    (5, 8),  # dup through SVLEN
    (7, 8),  # dup through SVLEN
    (8, 9),  # just past dup
    (13, 14),
    (14, 15),  # just past ins: an insertion's SVLEN adds no span
    (4369, 4370),  # block through its REF base
    (4375, 4376),  # block through LEN
    (4382, 4383),  # block through LEN
    (4383, 4384),  # just past block
    (4999, 5000),
    (5004, 5005),  # blockold through INFO END
    (5009, 5010),
    (5010, 5011),  # just past blockold
]

SOURCES = ["vcf", "vcf-noindex", "bcf"]

# A region read without an index warns that it scans the whole file.
pytestmark = pytest.mark.filterwarnings("ignore:.*has no index:UserWarning")


@pytest.fixture(scope="module")
def bcf_dir(tmp_path_factory, fixtures):
    """BCF copies of the fixtures, each with a CSI index, made with pysam."""
    pysam = pytest.importorskip("pysam")
    out = tmp_path_factory.mktemp("bcf")
    for name in FIXTURES:
        dest = out / name.replace(".vcf.gz", ".bcf")
        with (
            pysam.VariantFile(str(fixtures / name)) as src,
            pysam.VariantFile(str(dest), "wb", header=src.header) as dst,
        ):
            for rec in src:
                dst.write(rec)
        pysam.tabix_index(str(dest), preset="bcf", csi=True, force=True)
    return out


def _open(source, name, fixtures, tmp_path, request):
    if source == "vcf":
        return ox.VcfFile(fixtures / name)
    if source == "vcf-noindex":
        dest = tmp_path / name
        shutil.copyfile(fixtures / name, dest)
        return ox.VcfFile(dest)
    bcf_dir = request.getfixturevalue("bcf_dir")
    return ox.BcfFile(bcf_dir / name.replace(".vcf.gz", ".bcf"))


def _region_params():
    return [
        pytest.param(source, start, end, id=f"{source}-{start}-{end}")
        for source in SOURCES
        for start, end in WINDOWS
    ]


@pytest.mark.parametrize("name", FIXTURES)
@pytest.mark.parametrize("source", SOURCES)
def test_index_state(name, source, fixtures, tmp_path, request):
    f = _open(source, name, fixtures, tmp_path, request)
    assert f.has_index is (source != "vcf-noindex")


@pytest.mark.parametrize("name", FIXTURES)
@pytest.mark.parametrize("source, w_start, w_end", _region_params())
def test_region_returns_overlapping_records(
    name, source, w_start, w_end, fixtures, tmp_path, request
):
    f = _open(source, name, fixtures, tmp_path, request)
    # Half-open overlap with the spans above, in file order. Every record
    # spans at least one base, so no zero-length rule is needed.
    expected = [
        [rid] for rid, (s, e) in EXPECTED_SPANS.items() if s < w_end and e > w_start
    ]
    got = f.with_regions(("chrA", w_start, w_end)).read().column("id").to_pylist()
    assert got == expected


@pytest.mark.parametrize("name", FIXTURES)
@pytest.mark.parametrize("source", SOURCES)
def test_end_column(name, source, fixtures, tmp_path, request):
    f = _open(source, name, fixtures, tmp_path, request)
    rows = f.read(columns=["start", "end", "id"]).to_pylist()
    spans = {row["id"][0]: (row["start"], row["end"]) for row in rows}
    assert spans == EXPECTED_SPANS
