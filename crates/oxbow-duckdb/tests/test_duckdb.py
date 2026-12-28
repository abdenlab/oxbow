"""oxbow tables in DuckDB: every format the extension reads, checked
against oxbow's own reads of the same file, through SQL. The cases
follow the DataFusion crate's tests (`python/oxbow-datafusion/tests`).

Build the extension first: `python make_extension.py`.
"""

import json
import os
import re
from pathlib import Path

import duckdb
import pytest

import oxbow as ox

HERE = Path(__file__).resolve().parents[1]
FIXTURES = HERE.parents[1] / "fixtures"
EXTENSION = HERE / "build" / "oxbow.duckdb_extension"


@pytest.fixture
def con():
    if not EXTENSION.exists():
        pytest.fail(f"no extension at {EXTENSION}; run python make_extension.py")
    con = duckdb.connect(config={"allow_unsigned_extensions": "true"})
    con.execute(f"LOAD '{EXTENSION}'")
    return con


def one(con, sql: str):
    return con.sql(sql).fetchall()[0][0]


def call(function: str, f, **params) -> str:
    """The table function call that reads `f` as oxbow opened it: the
    same path and the same options."""
    args = [f"'{f._source.url()}'", f"options := '{json.dumps(f._options)}'"]
    args += [f"{k} := {v!r}" for k, v in params.items()]
    return f"{function}({', '.join(args)})"


def parts(capfd) -> list[int]:
    """The number of parts each scan planned, from the debug lines."""
    return [int(n) for n in re.findall(r"; (\d+) parts", capfd.readouterr().err)]


@pytest.fixture(autouse=True)
def debug(monkeypatch):
    monkeypatch.setenv("OXBOW_DEBUG", "1")


FILES = [
    ("read_bam", lambda: ox.BamFile(FIXTURES / "sample.bam")),
    ("read_bam", lambda: ox.BamFile(FIXTURES / "partition/multi.bam")),
    ("read_bam", lambda: ox.BamFile(FIXTURES / "long-cigar.bam")),
    ("read_vcf", lambda: ox.VcfFile(FIXTURES / "sample.vcf.gz")),
    ("read_vcf", lambda: ox.VcfFile(FIXTURES / "partition/multi.vcf.gz")),
    ("read_bcf", lambda: ox.BcfFile(FIXTURES / "sample.bcf")),
    ("read_bcf", lambda: ox.BcfFile(FIXTURES / "partition/multi.bcf")),
    ("read_bed", lambda: ox.BedFile(FIXTURES / "sample.bed.gz")),
    ("read_gff", lambda: ox.GffFile(FIXTURES / "sample.sorted.gff.gz")),
    ("read_gtf", lambda: ox.GtfFile(FIXTURES / "sample.sorted.gtf.gz")),
    ("read_fastq", lambda: ox.FastqFile(FIXTURES / "sample.fastq.gz")),
    ("read_fastq", lambda: ox.FastqFile(FIXTURES / "sample.fastq")),
]


@pytest.mark.parametrize("function,make", FILES)
def test_every_record(con, function, make):
    f = make()
    assert one(con, f"SELECT count(*) FROM {call(function, f)}") == f.read().num_rows


@pytest.mark.parametrize("function,make", FILES[:10])
def test_every_value(con, function, make):
    # Whole rows, compared as text: the same values in the same columns.
    f = make()
    want = f.read()
    got = con.sql(f"SELECT * FROM {call(function, f)}").to_arrow_table()
    assert got.column_names == want.column_names
    key = lambda row: json.dumps(row, default=str, sort_keys=True)
    assert sorted(map(key, got.to_pylist())) == sorted(map(key, want.to_pylist()))


def test_a_generic_tabix_file(con):
    f = ox.IntervalFile(FIXTURES / "sample.bed.gz", fields=[("name", "Utf8")])
    got = con.sql(f"SELECT chrom, start, \"end\", name FROM {call('read_tabix', f)}").fetchall()
    want = f.read()
    assert sorted(got) == sorted(zip(*[want.column(c).to_pylist() for c in ["chrom", "start", "end", "name"]]))


def test_bigwig_bigbed_and_zoom_levels(con):
    # A bbi file has no whole scan: compare with every contig read whole.
    for function, f in [("read_bigwig", ox.BigWigFile(FIXTURES / "partition/multi.bw")), ("read_bigbed", ox.BigBedFile(FIXTURES / "partition/multi.bb"))]:
        path = FIXTURES / ("partition/multi.bw" if function == "read_bigwig" else "partition/multi.bb")
        want = sum(f.with_regions((name, 0, length)).read().num_rows for name, length in f.contigs)
        assert one(con, f"SELECT count(*) FROM {function}('{path}')") == want
        for level in range(len(f.zoom_levels)):
            z = f.zoom(level)
            want = sum(z.with_regions((name, 0, length)).read().num_rows for name, length in f.contigs)
            assert one(con, f"SELECT count(*) FROM {function}('{path}', zoom := {level})") == want
        names = [r[0] for r in con.sql(f"DESCRIBE SELECT * FROM {function}('{path}', zoom := 0)").fetchall()]
        assert "sum_squares" in names


def test_bbi_region_queries_read_part_of_the_index(con, capfd):
    f = ox.BigWigFile(FIXTURES / "partition/multi.bw")
    path = FIXTURES / "partition/multi.bw"
    (chrom, length), *_ = f.contigs
    sql = f"SELECT count(*) FROM read_bigwig('{path}', min_partition_bytes := 0) WHERE chrom = '{chrom}' AND start < {length // 4} AND \"end\" > 0"
    assert one(con, sql) == f.with_regions((chrom, 0, length // 4)).read().num_rows
    whole = f"SELECT count(*) FROM read_bigwig('{path}', min_partition_bytes := 0)"
    one(con, whole)
    region, everything = parts(capfd)
    assert 0 < region < everything


def test_bad_zoom_levels(con):
    with pytest.raises(duckdb.Error, match="no level 99"):
        one(con, f"SELECT count(*) FROM read_bigwig('{FIXTURES / 'partition/multi.bw'}', zoom := 99)")


def test_fasta_records(con, capfd):
    for name in ["partition/multi.fa", "partition/multi.fa.gz"]:
        f = ox.FastaFile(FIXTURES / name)
        got = con.sql(f"SELECT name, length(sequence) FROM read_fasta('{FIXTURES / name}', min_partition_bytes := 0)").fetchall()
        assert dict(got) == dict(f.contigs)
        assert parts(capfd)[-1] > 1
        # Without the index, one whole scan.
        got = con.sql(f"SELECT name, length(sequence) FROM read_fasta('{FIXTURES / name}', index := 'none')").fetchall()
        assert dict(got) == dict(f.contigs)
        assert parts(capfd)[-1] == 1


def test_regions_takes_a_list_of_strings_or_intervals(con):
    path = FIXTURES / "partition/multi.bam"
    bam = ox.BamFile(path)

    def rows(regions: str):
        return sorted(con.sql(f"SELECT name, chrom, start FROM read_bam('{path}', regions := {regions})").fetchall())

    want = bam.with_regions(["c1:10,001-10,100", "c1:10,051-10,200", "c2:100,001"]).read(columns=["name", "chrom", "start"])
    want = sorted(zip(*(want.column(c).to_pylist() for c in ["name", "chrom", "start"])))
    assert len(want) > 0
    # Overlapping items read each record once, as in with_regions.
    assert rows("['c1:10,001-10,100', 'c1:10,051-10,200', 'c2:100,001']") == want
    structs = "[{'chrom': 'c1', 'start': 10000, 'end': 10100}, {'chrom': 'c1', 'start': 10050, 'end': 10200}, {'chrom': 'c2', 'start': 100000, 'end': NULL}]"
    assert rows(structs) == want
    # The fields are found by name, in any order, and others are ignored,
    # as a table of intervals is read in Python.
    reordered = "[{'start': 10000, 'name': 'a', 'chrom': 'c1', 'end': 10100}]"
    assert rows(reordered) == rows("['c1:10,001-10,100']") != []
    # Any integer type is accepted.
    small = "[{'chrom': 'c1', 'start': 10000::INTEGER, 'end': 10100::UBIGINT}]"
    assert rows(small) == rows("['c1:10,001-10,100']")
    # An empty list is an empty union, and NULL is no restriction.
    assert rows("[]") == []
    assert rows('CAST([] AS STRUCT(chrom VARCHAR, start BIGINT, "end" BIGINT)[])') == []
    assert len(rows("NULL")) == bam.read().num_rows


@pytest.mark.parametrize(
    "regions,message",
    [
        ("""'{"union": [["c1", 0, 10]]}'""", "the JSON form is gone"),
        ("'c1:0-10'", "1-based"),
        ("'*'", "not a region"),
        ("1", "not a string or a list"),
        ("[{'chr': 'c1', 'start': 0, 'end': 10}]", 'with no "chrom"'),
        ("[{'chrom': 'c1', 'start': '0', 'end': 10}]", "must be an integer"),
        ("[1, 2]", "not a region"),
        ("['c1:0-10']", "1-based"),
        ("[{'chrom': 'c1', 'start': 10, 'end': 5}]", "at least the start"),
    ],
)
def test_bad_regions_say_what_is_accepted(con, regions, message):
    path = FIXTURES / "partition/multi.bam"
    with pytest.raises(duckdb.Error, match=message) as e:
        con.sql(f"SELECT count(*) FROM read_bam('{path}', regions := {regions})").fetchall()
    assert "a list of region strings" in str(e.value)


def test_regions_takes_one_region_string(con):
    # A bare VARCHAR is one region, as with_regions("c1:10,001-10,100")
    # reads it (UR-O3).
    path = FIXTURES / "partition/multi.bam"

    def count(regions: str):
        return one(con, f"SELECT count(*) FROM read_bam('{path}', regions := {regions})")

    bam = ox.BamFile(path)
    assert count("'c1:10,001-10,100'") == count("['c1:10,001-10,100']") > 0
    assert count("'c2'") == bam.with_regions("c2").read().num_rows > 0


def test_a_region_query_matches_a_region_read(con):
    f = ox.BamFile(FIXTURES / "partition/multi.bam")
    sql = f"SELECT count(*) FROM {call('read_bam', f)} WHERE chrom = 'c1' AND start < 150000 AND \"end\" > 50000"
    assert one(con, sql) == f.with_regions(("c1", 50_000, 150_000)).read().num_rows


def test_filters_choose_the_parts_read(con, capfd):
    f = ox.BamFile(FIXTURES / "partition/multi.bam")
    t = call("read_bam", f, min_partition_bytes=0)
    one(con, f"SELECT count(*) FROM {t}")
    one(con, f"SELECT count(*) FROM {t} WHERE chrom = 'c2' AND start < 10000")
    assert one(con, f"SELECT count(*) FROM {t} WHERE chrom = 'nope'") == 0
    everything, region, nothing = parts(capfd)
    assert everything > 4
    assert region == 1
    assert nothing == 0


@pytest.mark.parametrize("name", ["a?b.bam", "c#d.bam"])
def test_a_local_name_with_a_query_or_fragment_character_finds_its_index(con, capfd, tmp_path, name):
    # A local path is not a URL: the index beside a?b.bam is a?b.bam.bai,
    # not a.bai?b.bam. With the index the scan plans many parts; without
    # it, one.
    (tmp_path / name).write_bytes((FIXTURES / "partition/multi.bam").read_bytes())
    (tmp_path / (name + ".bai")).write_bytes((FIXTURES / "partition/multi.bam.bai").read_bytes())
    n = ox.BamFile(FIXTURES / "partition/multi.bam").read().num_rows
    assert one(con, f"SELECT count(*) FROM read_bam('{tmp_path / name}', min_partition_bytes := 0)") == n
    assert parts(capfd)[0] > 4


def test_other_filter_shapes(con):
    f = ox.BamFile(FIXTURES / "partition/multi.bam")
    # Unplaced reads have no start, and no comparison holds for them.
    rows = [(c, s) for c, s in zip(*[f.read().column(c).to_pylist() for c in ["chrom", "start"]]) if s is not None]
    t = call("read_bam", f, min_partition_bytes=0)
    cases = {
        "chrom IN ('c1', 'c3') AND start BETWEEN 1000 AND 90000": lambda c, s: c in ("c1", "c3") and 1000 <= s <= 90000,
        "(chrom = 'c1' AND start < 1000) OR (chrom = 'c2' AND start >= 100000)": lambda c, s: (c == "c1" and s < 1000) or (c == "c2" and s >= 100000),
        "50000 > start AND chrom = 'c3'": lambda c, s: s < 50000 and c == "c3",
        "start > 100000 AND start <= 100000": lambda c, s: False,
    }
    for where, keep in cases.items():
        assert one(con, f"SELECT count(*) FROM {t} WHERE {where}") == sum(keep(c, s) for c, s in rows), where


def test_numeric_contig_names(con, capfd):
    # A contig named '20' is a string, not the number 20.
    f = ox.VcfFile(FIXTURES / "sample.vcf.gz")
    chroms = f.read().column("chrom").to_pylist()
    assert one(con, f"SELECT count(*) FROM {call('read_vcf', f)} WHERE chrom = '14'") == chroms.count("14")
    assert "Chrom([\"14\"])" in capfd.readouterr().err


def test_the_options_carry_over(con):
    # The declaration carries over; DuckDB selects the columns.
    f = ox.BamFile(FIXTURES / "sample.bam", coords="11")
    t = call("read_bam", f)
    assert [r[0] for r in con.sql(f"DESCRIBE SELECT * FROM {t}").fetchall()] == f.columns
    starts = f.read().column("start").to_pylist()
    assert one(con, f"SELECT min(start) FROM {t}") == min(starts)
    # 1-based filters reach the index as 1-based.
    s = sorted(starts)[len(starts) // 2]
    assert one(con, f"SELECT count(*) FROM {t} WHERE start = {s}") == starts.count(s)


def test_vcf_options(con):
    f = ox.VcfFile(FIXTURES / "sample.vcf.gz", info_fields=["DP"], samples=[])
    got = con.sql(f"SELECT * FROM {call('read_vcf', f)} LIMIT 1").to_arrow_table()
    assert got.column_names == f.read().column_names


def test_limit_and_projection(con):
    f = ox.BamFile(FIXTURES / "partition/multi.bam")
    assert len(con.sql(f"SELECT name FROM {call('read_bam', f)} LIMIT 7").fetchall()) == 7
    assert one(con, f"SELECT sum(mapping_quality) FROM {call('read_bam', f)}") == sum(f.read().column("mapping_quality").to_pylist())


def test_batch_size(con):
    f = ox.BamFile(FIXTURES / "partition/multi.bam")
    assert one(con, f"SELECT count(*) FROM {call('read_bam', f, batch_size=100)}") == f.read().num_rows


def test_indexes(con, capfd):
    bam = FIXTURES / "partition/multi.bam"
    n = ox.BamFile(bam).read().num_rows
    assert one(con, f"SELECT count(*) FROM read_bam('{bam}', index := '{bam}.bai', min_partition_bytes := 0)") == n
    assert parts(capfd)[-1] > 1
    assert one(con, f"SELECT count(*) FROM read_bam('{bam}', index := 'none')") == n
    assert parts(capfd)[-1] == 1


def test_errors(con):
    bam = FIXTURES / "sample.bam"
    with pytest.raises(duckdb.Error, match="no index at"):
        one(con, f"SELECT count(*) FROM read_bam('{bam}', index := '{bam}.nope')")
    with pytest.raises(duckdb.Error, match="bad BAM options"):
        one(con, f"SELECT count(*) FROM read_bam('{bam}', options := '{{\"nope\": 1')")
    with pytest.raises(duckdb.Error):
        one(con, f"SELECT count(*) FROM read_bam('{FIXTURES / 'no-such.bam'}')")
    with pytest.raises(duckdb.Error):
        one(con, f"SELECT count(*) FROM read_bam('{FIXTURES / 'sample.vcf.gz'}')")


@pytest.mark.network
def test_a_public_bam_on_s3(con):
    if not os.environ.get("OXBOW_NETWORK"):
        pytest.skip("needs OXBOW_NETWORK=1")
    con.execute("INSTALL httpfs; LOAD httpfs")
    url = "s3://1000genomes/phase3/data/HG00096/alignment/HG00096.mapped.ILLUMINA.bwa.GBR.low_coverage.20120522.bam"
    n = one(con, f"""SELECT count(*) FROM read_bam('{url}') WHERE chrom = '20' AND start < 1010000 AND "end" > 1000000""")
    assert n == 455


def test_opening_through_the_registry(con, tmp_path):
    """Behavior that moving onto oxbow's openings brings (crate plan,
    decision 7)."""
    import shutil

    # A BAM's index is also looked for with the extension replaced: x.bai.
    shutil.copy(FIXTURES / "sample.bam", tmp_path / "x.bam")
    n = one(con, f"SELECT count(*) FROM read_bam('{tmp_path / 'x.bam'}', index := 'none')")
    shutil.copy(FIXTURES / "sample.bam.bai", tmp_path / "x.bai")
    chrom = one(con, f"SELECT chrom FROM read_bam('{tmp_path / 'x.bam'}') LIMIT 1")
    region = f"SELECT count(*) FROM read_bam('{tmp_path / 'x.bam'}') WHERE chrom = '{chrom}'"
    assert 0 < one(con, region) <= n

    # read_bigwig checks the kind.
    with pytest.raises(duckdb.Error, match="opened as a bigWig but is a bigBed"):
        one(con, f"SELECT count(*) FROM read_bigwig('{FIXTURES / 'sample.bb'}')")

    # A .gzi that is named but never read is an error, not ignored.
    with pytest.raises(duckdb.Error, match="gzi := names a .gzi"):
        one(con, f"SELECT count(*) FROM read_fasta('{FIXTURES / 'partition/multi.fa'}', gzi := '{FIXTURES / 'partition/multi.fa.gz.gzi'}')")
