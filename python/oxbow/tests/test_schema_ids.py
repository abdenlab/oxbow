"""Every reader labels its schema with `composeq:schema`, and a
projection keeps the label."""

import pytest

import oxbow as ox


def schema_id(t):
    return (t.schema.metadata or {}).get(b"composeq:schema", b"").decode()


@pytest.mark.parametrize(
    "open_, region, expected",
    [
        (lambda f: ox.FastqFile(f / "sample.fastq"), None, "sequence/0.1"),
        (lambda f: ox.BedFile(f / "sample.bed.gz"), "chr1", "interval/0.1"),
        (lambda f: ox.BigBedFile(f / "sample.bb"), "chr21", "interval/0.1"),
        (lambda f: ox.BigWigFile(f / "sample.bw"), "chr21", "signal-runs/0.1"),
        (lambda f: ox.BigWigFile(f / "sample.bw").zoom(0), "chr21", "signal-runs/0.1"),
        (lambda f: ox.VcfFile(f / "sample.vcf.gz"), None, "variant/0.1"),
        (lambda f: ox.BamFile(f / "sample.bam"), "chr1", "alignment/0.1"),
        (lambda f: ox.GffFile(f / "sample.sorted.gff.gz"), "chr1", "feature/0.1"),
    ],
)
def test_reader_schema_ids(fixtures, open_, region, expected):
    t = open_(fixtures)
    table = t.with_regions(region).read() if region else t.read()
    assert schema_id(table) == expected
    one = [table.column_names[0]]
    assert (
        schema_id(
            t.with_regions(region).read(columns=one) if region else t.read(columns=one)
        )
        == expected
    )
