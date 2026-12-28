"""1-based output: every start and single-position column
one greater and labeled `composeq:base = "1"`; `end` unchanged."""

import pytest

import oxbow as ox

READERS = [
    (
        lambda f, c: ox.BedFile(f / "sample.bed.gz", bed_schema="bed9", coords=c),
        "chr1",
        ["start", "thick_start"],
    ),
    (lambda f, c: ox.BigWigFile(f / "sample.bw", coords=c), "chr21", ["start"]),
    (lambda f, c: ox.BigBedFile(f / "sample.bb", coords=c), "chr21", ["start"]),
    (lambda f, c: ox.VcfFile(f / "sample.vcf.gz", coords=c), "1", ["start"]),
    (
        lambda f, c: ox.BamFile(f / "sample.bam", coords=c),
        "chr1",
        ["start", "mate_start"],
    ),
    (lambda f, c: ox.GffFile(f / "sample.sorted.gff.gz", coords=c), "chr1", ["start"]),
]


@pytest.mark.parametrize("open_, region, positions", READERS)
def test_one_based(fixtures, open_, region, positions):
    zero = open_(fixtures, "01").with_regions(region).read()
    one_table = open_(fixtures, "11")
    one = one_table.with_regions(region).read()
    assert one.num_rows == zero.num_rows > 0
    for name in one.column_names:
        field = one.schema.field(name)
        labeled = (field.metadata or {}).get(b"composeq:base") == b"1"
        if name in positions:
            assert labeled, name
            assert one.column(name).to_pylist() == [
                None if v is None else v + 1 for v in zero.column(name).to_pylist()
            ]
        else:
            assert not labeled, name
            assert one.column(name).equals(zero.column(name)), name
    assert one_table.schema.field("start").metadata[b"composeq:base"] == b"1"


def test_kernel_refuses_one_based(fixtures):
    """A 1-based label is refused, not corrected: the kernel computes on
    canonical positions."""
    bam = ox.BamFile(fixtures / "sample.bam", coords="11")
    t = bam.with_regions("chr1").read()
    with pytest.raises(ValueError, match="canonical"):
        ox.rasterize(
            t, grid=ox.grid(contigs=bam.contigs, bin_size=1000), aggregates=["count"]
        )
