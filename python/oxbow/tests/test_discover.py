"""Which records discovery reads: the core plans the reads. With an
index, the first ``n`` records are those of each contig in the order of
``contigs``, then the unplaced records; without one, the first ``n``
records of the file."""

import shutil

import pysam
import pytest

import oxbow as ox


def _write_bam(path, placed, unplaced=()):
    """An indexed BAM with two contigs. ``placed`` is a list of ``(contig,
    tags)``, in file order; ``unplaced`` a list of tags for unplaced reads,
    which come last."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "c1", "LN": 1000}, {"SN": "c2", "LN": 1000}],
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (contig, tags) in enumerate([*placed, *(("*", t) for t in unplaced)]):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"r{i}"
            a.query_sequence = "ACGT"
            a.query_qualities = pysam.qualitystring_to_array("IIII")
            if contig == "*":
                a.flag = 4
                a.reference_id = -1
                a.reference_start = -1
            else:
                a.reference_id = out.header.get_tid(contig)
                a.reference_start = 10 + i
                a.mapping_quality = 60
                a.cigarstring = "4M"
            a.set_tags(tags)
            out.write(a)
    pysam.index(str(path))
    return path


@pytest.fixture
def two_contig_bam(tmp_path):
    # Three records on c1 with NM only, then records on c2 with XT too.
    placed = [("c1", [("NM", 0)])] * 3 + [("c2", [("NM", 1), ("XT", "u")])] * 4
    return _write_bam(tmp_path / "two.bam", placed, unplaced=[[("XU", 7)]])


def names(found):
    return [d["name"] for d in found]


def test_a_tag_on_a_later_contig_is_found_when_the_first_is_short(two_contig_bam):
    bam = ox.BamFile(two_contig_bam)
    assert bam.has_index
    # c1 holds 3 records, fewer than 5: c2 is read for the rest.
    assert names(bam.discover_tags(5)) == ["NM", "XT"]
    assert names(bam.with_tags(ox.discover(5)).tags) == ["NM", "XT"]
    # 3 records are all on c1.
    assert names(bam.discover_tags(3)) == ["NM"]


def test_unplaced_records_follow_the_contigs(two_contig_bam):
    bam = ox.BamFile(two_contig_bam)
    # 7 placed records: the 8th is the unplaced one.
    assert names(bam.discover_tags(7)) == ["NM", "XT"]
    assert names(bam.discover_tags(8)) == ["NM", "XT", "XU"]
    # The whole file, unplaced records included.
    assert names(bam.discover_tags(-1)) == ["NM", "XT", "XU"]


def test_a_count_past_u64_reads_the_whole_file(two_contig_bam):
    # More records than any file holds: the whole file, as -1 reads it, not
    # an OverflowError from the binding.
    bam = ox.BamFile(two_contig_bam)
    assert names(bam.discover_tags(2**64)) == ["NM", "XT", "XU"]
    assert names(bam.with_tags(ox.discover(2**70)).tags) == ["NM", "XT", "XU"]


def test_declared_regions_do_not_limit_discovery(two_contig_bam):
    bam = ox.BamFile(two_contig_bam).with_regions("c1")
    assert names(bam.discover_tags(5)) == ["NM", "XT"]
    assert names(bam.discover_tags(-1)) == ["NM", "XT", "XU"]


def test_without_an_index_the_file_is_read_from_its_start(two_contig_bam, tmp_path):
    alone = tmp_path / "alone.bam"
    shutil.copy(two_contig_bam, alone)
    bam = ox.BamFile(alone)
    assert not bam.has_index
    assert names(bam.discover_tags(3)) == ["NM"]
    assert names(bam.discover_tags(5)) == ["NM", "XT"]
    assert names(bam.discover_tags(-1)) == ["NM", "XT", "XU"]


def _write_vcf(path, rows):
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=c1,length=1000>\n"
        "##contig=<ID=c2,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    path.write_text(
        header + "".join(f"{c}\t{p}\t.\tA\tG\t.\t.\t{info}\n" for c, p, info in rows)
    )
    return path


VCF_ROWS = [
    ("c1", 5, "XA=1"),
    ("c1", 9, "XA=2"),
    ("c2", 5, "XA=3;XB=x"),
    ("c2", 9, "XA=4;XB=y"),
]


def test_an_info_key_on_a_later_contig_is_found_when_the_first_is_short(tmp_path):
    plain = _write_vcf(tmp_path / "v.vcf", VCF_ROWS)
    pysam.tabix_index(str(plain), preset="vcf")
    vcf = ox.VcfFile(tmp_path / "v.vcf.gz")
    assert vcf.has_index
    assert names(vcf.discover_info_fields(3)) == ["XA", "XB"]
    assert names(vcf.discover_info_fields(2)) == ["XA"]


def test_an_unindexed_vcf_is_read_from_its_start(tmp_path):
    vcf = ox.VcfFile(_write_vcf(tmp_path / "v.vcf", VCF_ROWS))
    assert not vcf.has_index
    assert names(vcf.discover_info_fields(2)) == ["XA"]
    assert names(vcf.discover_info_fields(3)) == ["XA", "XB"]


def test_an_unindexed_sam_is_read_from_its_start(tmp_path):
    rec = "r{}\t0\t{}\t{}\t60\t4M\t*\t0\t0\tACGT\tIIII\t{}\n"
    path = tmp_path / "u.sam"
    path.write_text(
        "@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:100\n"
        + rec.format(1, "c1", 1, "NM:i:0")
        + rec.format(2, "c2", 1, "NM:i:0\tXT:Z:u")
    )
    sam = ox.SamFile(path)
    assert names(sam.discover_tags(1)) == ["NM"]
    assert names(sam.discover_tags(2)) == ["NM", "XT"]


@pytest.mark.parametrize("indexed", [True, False])
def test_cram_discovery_with_and_without_its_index(fixtures, tmp_path, indexed):
    cram_dir = fixtures / "cram"
    path = cram_dir / "reads.cram"
    if not indexed:
        path = tmp_path / "alone.cram"
        shutil.copy(cram_dir / "reads.cram", path)
    cram = ox.CramFile(path, reference=cram_dir / "ref.fa")
    assert cram.has_index is indexed
    found = {d["name"]: d["type"] for d in cram.discover_tags(50)}
    assert found["AS"] == "int" and found["RG"] == "string"


def test_an_error_building_a_scan_is_raised(two_contig_bam, monkeypatch):
    # Discovery no longer reads a ValueError as "this file reads no
    # regions" and falls back to the file's start.
    def refuse(self, *args, **kwargs):
        raise ValueError("cannot build this scan")

    bam = ox.BamFile(two_contig_bam)
    monkeypatch.setattr(ox.BamFile, "scan", refuse)
    with pytest.raises(ValueError, match="cannot build this scan"):
        bam.discover_tags(5)
