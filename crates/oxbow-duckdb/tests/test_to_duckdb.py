"""Data sources of the Python package read through this extension, with the
same path, options and index (relation.py).

Build the extension first: `python make_extension.py`.
"""

import re
from pathlib import Path

import duckdb
import pytest

from relation import _call, _load, to_duckdb

import oxbow as ox

HERE = Path(__file__).resolve().parents[1]
FIXTURES = HERE.parents[1] / "fixtures"
EXTENSION = HERE / "build" / "oxbow.duckdb_extension"


@pytest.fixture
def con():
    if not EXTENSION.exists():
        pytest.fail(f"no extension at {EXTENSION}; run python make_extension.py")
    return duckdb.connect(config={"allow_unsigned_extensions": "true"})


def rows(rel):
    return rel.fetchall()


def count(con, sql: str) -> int:
    return con.sql(sql).fetchall()[0][0]


def test_a_view_can_be_queried_again(con):
    bam = ox.BamFile(FIXTURES / "partition/multi.bam")
    to_duckdb(bam, con, "reads", extension=EXTENSION)
    n = bam.read().num_rows
    assert count(con, "SELECT count(*) FROM reads") == n
    assert count(con, "SELECT count(*) FROM reads") == n
    # The relation is lazy too, and runs again on each read.
    rel = to_duckdb(bam, con)
    assert rows(rel.aggregate("count(*)")) == rows(rel.aggregate("count(*)")) == [(n,)]


def test_the_options_carry_over(con):
    bam = ox.BamFile(FIXTURES / "sample.bam", tags=[("NM", "i")], coords="11")
    rel = to_duckdb(bam, con, extension=EXTENSION)
    want = bam.read(columns=["name", "start", "tags"]).to_pylist()
    # A parallel scan does not keep file order.
    got = rel.select("name, start, tags").order("name, start").fetchall()
    want = sorted((r["name"], r["start"], r["tags"]) for r in want)
    assert want == got


def test_a_filter_reads_only_its_region(con, capfd, monkeypatch):
    monkeypatch.setenv("OXBOW_DEBUG", "1")
    bam = ox.BamFile(FIXTURES / "partition/multi.bam")
    to_duckdb(bam.with_partitions(min_bytes=0), con, "reads", extension=EXTENSION)
    capfd.readouterr()
    count(con, "SELECT count(*) FROM reads")
    whole = [int(n) for n in re.findall(r"; (\d+) parts", capfd.readouterr().err)]
    sql = "SELECT count(*) FROM reads WHERE chrom = 'c2' AND start < 2000"
    n = count(con, sql)
    narrow = [int(n) for n in re.findall(r"; (\d+) parts", capfd.readouterr().err)]
    assert n == bam.with_regions("c2:1-2,000").read().num_rows
    assert whole and narrow and sum(narrow) < sum(whole), (whole, narrow)


@pytest.mark.parametrize(
    "make",
    [
        lambda: ox.VcfFile(FIXTURES / "sample.vcf.gz"),
        lambda: ox.BcfFile(FIXTURES / "sample.bcf"),
        lambda: ox.BedFile(FIXTURES / "sample.bed.gz"),
        lambda: ox.GffFile(FIXTURES / "sample.sorted.gff.gz"),
        lambda: ox.GtfFile(FIXTURES / "sample.sorted.gtf.gz"),
        lambda: ox.FastaFile(FIXTURES / "slices.fa"),
        lambda: ox.FastqFile(FIXTURES / "sample.fastq.gz"),
        lambda: ox.IntervalFile(
            FIXTURES / "sample.bed.gz", fields=[None, None, None, ("name", "str")]
        ),
        lambda: ox.BamFile(FIXTURES / "sample.bam", index=False),
        lambda: ox.SamFile(FIXTURES / "sample.sam.gz"),
        lambda: ox.CramFile(FIXTURES / "cram" / "reads-embed.cram"),
    ],
    ids=[
        "vcf",
        "bcf",
        "bed",
        "gff",
        "gtf",
        "fasta",
        "fastq",
        "interval",
        "bam-no-index",
        "sam",
        "cram-embedded-reference",
    ],
)
def test_every_format(con, make):
    f = make()
    assert rows(to_duckdb(f, con, extension=EXTENSION).aggregate("count(*)")) == [
        (f.read().num_rows,)
    ]


@pytest.mark.parametrize(
    "make",
    [
        lambda: ox.BigWigFile(FIXTURES / "sample.bw"),
        lambda: ox.BigBedFile(FIXTURES / "sample.bb"),
        lambda: ox.BigWigFile(FIXTURES / "sample.bw").zoom(1),
    ],
    ids=["bigwig", "bigbed", "zoom"],
)
def test_bbi(con, make):
    f = make()
    want = f.read().num_rows
    assert rows(to_duckdb(f, con, extension=EXTENSION).aggregate("count(*)")) == [
        (want,)
    ]


def test_the_shared_connection(monkeypatch):
    monkeypatch.setenv("OXBOW_DUCKDB_EXTENSION", str(EXTENSION))
    bam = ox.BamFile(FIXTURES / "sample.bam")
    assert rows(to_duckdb(bam).aggregate("count(*)")) == [(bam.read().num_rows,)]


def test_errors(con):
    bam = ox.BamFile(FIXTURES / "sample.bam")
    with pytest.raises(ValueError, match="no path or URL"):
        to_duckdb(
            ox.BamFile((FIXTURES / "sample.bam").read_bytes()), con, extension=EXTENSION
        )
    with pytest.raises(NotImplementedError, match="CRAM's reference"):
        to_duckdb(
            ox.CramFile(
                FIXTURES / "cram/reads.cram", reference=FIXTURES / "cram/ref.fa"
            ),
            con,
        )
    with pytest.raises(RuntimeError, match="allow_unsigned_extensions"):
        to_duckdb(bam, duckdb.connect(), extension=EXTENSION)
    with pytest.raises(FileNotFoundError):
        to_duckdb(bam, con, extension=HERE / "nope.duckdb_extension")


def test_no_extension_named(con, monkeypatch):
    monkeypatch.delenv("OXBOW_DUCKDB_EXTENSION", raising=False)
    with pytest.raises(RuntimeError, match="OXBOW_DUCKDB_EXTENSION"):
        to_duckdb(ox.BamFile(FIXTURES / "sample.bam"), con)


def test_declared_regions_and_partitions(con, capfd, monkeypatch):
    monkeypatch.setenv("OXBOW_DEBUG", "1")
    bam = ox.BamFile(FIXTURES / "partition/multi.bam")
    # A union with overlapping items that the index splits in two.
    elements = ["c1:10,001-10,100", "c1:10,051-10,200", "c2"]
    src = bam.with_regions(elements).with_partitions(2, min_bytes=0)
    assert src.num_partitions == 2
    to_duckdb(src, con, "reads", extension=EXTENSION)
    capfd.readouterr()
    got = con.sql("SELECT name, chrom, start FROM reads").fetchall()
    # The declared union is read in more than one part.
    planned = [int(n) for n in re.findall(r"; (\d+) parts", capfd.readouterr().err)]
    assert planned and planned[-1] > 1, planned
    want = bam.with_regions(elements).read(columns=["name", "chrom", "start"])
    want = list(zip(*(want.column(c).to_pylist() for c in ["name", "chrom", "start"])))
    assert len(want) > 0 and sorted(got) == sorted(want)
    # The list is a union: the overlapping items read each record once.
    assert len(got) == len(set(got))
    # A filter on the locus applies to the declared rows only.
    assert count(con, "SELECT count(*) FROM reads WHERE chrom = 'c3'") == 0
    one = bam.with_regions(ox.union(elements))
    rel = to_duckdb(one, con, extension=EXTENSION)
    assert rows(rel.aggregate("count(*)")) == [(one.read().num_rows,)]


def test_a_declaration_with_an_open_end(con):
    bam = ox.BamFile(FIXTURES / "partition/multi.bam")
    src = bam.with_regions("c2:100,001")
    assert src._core_query() == {"declared": {"union": [["c2", 100_000, None]]}}
    call = _call(src, **src._engine_declarations("DuckDB"))
    assert "regions := [{'chrom': 'c2', 'start': 100000, 'end': NULL}]" in call
    rel = to_duckdb(src, con, extension=EXTENSION)
    got = sorted(rel.select("name, start").fetchall())
    want = src.read(columns=["name", "start"])
    assert want.num_rows > 0
    assert got == sorted(zip(want["name"].to_pylist(), want["start"].to_pylist()))


def test_a_region_without_an_index(con, tmp_path):
    """A text file without an index reads a declared region by scanning it,
    through the same restricted table as ``read()``."""
    import shutil

    path = tmp_path / "sample.bed.gz"
    shutil.copyfile(FIXTURES / "sample.bed.gz", path)
    with pytest.warns(UserWarning, match="no index"):
        src = ox.BedFile(path).with_regions("chr1")
    want = src.read(columns=["chrom", "start", "end"])
    assert want.num_rows > 0
    rel = to_duckdb(src, con, extension=EXTENSION)
    got = sorted(rel.select('chrom, start, "end"').fetchall())
    assert got == sorted(zip(*(want[c].to_pylist() for c in want.column_names)))


def test_an_opened_file_is_kept_between_queries(con, tmp_path):
    import shutil

    _load(con, EXTENSION)
    path, index = tmp_path / "kept.bam", tmp_path / "kept.bai"
    shutil.copy(FIXTURES / "partition/multi.bam", path)
    shutil.copy(FIXTURES / "partition/multi.bam.bai", index)
    sql = f"SELECT count(*) FROM read_bam('{path}', index := '{index}') WHERE chrom = 'c2'"
    first = count(con, sql)
    assert first > 0
    # The index named is gone from disk, and a new opening would fail; the
    # opened file is taken from the cache, index and all.
    index.unlink()
    assert count(con, sql) == first
    # A file of another size at the same path is opened again, and now
    # finds no index.
    shutil.copy(FIXTURES / "sample.bam", path)
    with pytest.raises(Exception, match="no index"):
        count(con, sql)


def test_sam_filters_go_to_its_index(con):
    sam = ox.SamFile(FIXTURES / "sample.sam.gz")
    to_duckdb(sam, con, "s", extension=EXTENSION)
    assert count(con, "SELECT count(*) FROM s WHERE chrom = 'chr1'") == (
        sam.with_regions("chr1").read().num_rows
    )


def test_a_cram_with_an_external_reference_is_refused(con):
    cram = FIXTURES / "cram"
    with pytest.raises(NotImplementedError, match="reference"):
        to_duckdb(
            ox.CramFile(cram / "reads.cram", reference=cram / "ref.fa"),
            con,
            extension=EXTENSION,
        )


def test_a_path_with_a_quote(con, tmp_path):
    import shutil

    path = tmp_path / "it's.bam"
    shutil.copy(FIXTURES / "sample.bam", path)
    shutil.copy(FIXTURES / "sample.bam.bai", f"{path}.bai")
    bam = ox.BamFile(path)
    assert rows(to_duckdb(bam, con, extension=EXTENSION).aggregate("count(*)")) == [
        (bam.read().num_rows,)
    ]


def test_a_bgzipped_fasta(con):
    fa = ox.FastaFile(FIXTURES / "partition" / "multi.fa.gz")
    assert rows(to_duckdb(fa, con, extension=EXTENSION).aggregate("count(*)")) == [
        (fa.read().num_rows,)
    ]
