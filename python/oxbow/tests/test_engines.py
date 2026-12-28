"""The query engines: the DuckDB relation and the DataFusion table, and the
keywords of every ``to_*`` conversion.

DuckDB reads the records through Arrow. Most DataFusion tests use a stub
``oxbow_datafusion`` module; the real one is a package of its own, and its
test is skipped unless ``datafusion`` and ``oxbow_datafusion`` are installed.
"""

from __future__ import annotations

import gc
import inspect
import io
import json
import pathlib
import sys
import types
from collections import Counter
from typing import Any, cast

import duckdb
import polars as pl
import pyarrow as pa
import pyarrow.compute as pc
import pytest
from _arrow import decoded
from _catalog import CASES, Case, ids

import oxbow as ox
from oxbow import _duckdb
from oxbow import io as oxio

# The CRAM case opens its file with an external reference, which
# DataFusion cannot be given yet.
ENGINE_CASES = [c for c in CASES if c.id != "cram"]

# The ``kind`` that DataFusion's open_table is given for each format class.
KIND = {
    ox.BamFile: "bam",
    ox.SamFile: "sam",
    ox.CramFile: "cram",
    ox.VcfFile: "vcf",
    ox.BcfFile: "bcf",
    ox.BedFile: "bed",
    ox.GffFile: "gff",
    ox.GtfFile: "gtf",
    ox.IntervalFile: "tabix",
    ox.BigWigFile: "bbi",
    ox.BigBedFile: "bbi",
    ox.FastaFile: "fasta",
    ox.FastqFile: "fastq",
}

# The declarations used by the tests of regions and partitions; the
# core's JSON for those regions, which DataFusion takes: one union of
# 0-based half-open intervals, with null for an open end.
REGIONS = ["chr1:1-100", "chr2"]
REGIONS_INTERVALS = [("chr1", 0, 100), ("chr2", 0, None)]


def expected_index(fixtures: pathlib.Path, case: Case) -> str:
    """The index path that DataFusion is given for ``case``, or "none"."""
    if case.indexed and case.index_suffixes:
        return str(fixtures / (case.path + case.index_suffixes[0]))
    return "none"


def _no_url_sources(fixtures: pathlib.Path):
    """BAM readers over sources that have no path or URL."""
    from obstore.store import LocalStore

    data = (fixtures / "sample.bam").read_bytes()
    yield "bytes", lambda: ox.BamFile(data, index=False)
    yield "file object", lambda: ox.BamFile(io.BytesIO(data), index=False)
    yield (
        "obstore",
        lambda: ox.BamFile(oxio.ObstoreFile(LocalStore(fixtures), "sample.bam")),
    )


@pytest.fixture(scope="module")
def bam(fixtures):
    return ox.BamFile(fixtures / "sample.bam")


# DuckDB, through Arrow.


def _arrow(rel: duckdb.DuckDBPyRelation) -> pa.Table:
    table = rel.to_arrow_table()
    assert table is not None
    return table


def sorted_rows(table: pa.Table) -> pl.DataFrame:
    """``table`` in a canonical row order: by its scalar columns, then by a
    hash of the whole row, which covers the nested columns that Polars
    cannot sort by. ``table`` must have no dictionaries."""
    df = cast("pl.DataFrame", pl.from_arrow(table))
    keys = [name for name, dtype in df.schema.items() if not dtype.is_nested()]
    df = df.with_columns(_hash=df.hash_rows())
    return df.sort([*keys, "_hash"], nulls_last=True).drop("_hash")


def assert_same_rows_any_order(duck: pa.Table, read: pa.Table) -> None:
    """Assert that DuckDB's table holds the rows of ``read``, in any order.

    DuckDB has no dictionaries, renames list items and drops nullability,
    so its table is cast to the read's types, with dictionaries decoded.
    The cast fails for a column whose values do not convert.
    """
    plain = decoded(read)
    assert duck.column_names == plain.column_names
    assert duck.num_rows == plain.num_rows
    assert sorted_rows(duck.cast(plain.schema)).equals(sorted_rows(plain))


def count(con: duckdb.DuckDBPyConnection, sql: str) -> int:
    return cast("Any", con.sql(sql)).fetchall()[0][0]


@pytest.fixture
def con():
    c = duckdb.connect()
    yield c
    c.close()


@pytest.fixture
def scanned(monkeypatch) -> list[list[str] | None]:
    """The columns of each scan that a test makes."""
    calls: list[list[str] | None] = []
    scan = ox.DataSource.scan

    def recorded(self, *, columns=None, **kwargs):
        calls.append(columns)
        return scan(self, columns=columns, **kwargs)

    monkeypatch.setattr(ox.DataSource, "scan", recorded)
    return calls


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_duckdb_query_holds_the_rows_of_read(fixtures, con, case):
    reader = case.make(fixtures, **case.keyed)
    assert_same_rows_any_order(_arrow(reader.to_duckdb(con)), reader.read())


def test_duckdb_reads_a_zoom_level(fixtures, con):
    zoom = ox.BigWigFile(fixtures / "sample.bw").zoom(1)
    assert_same_rows_any_order(_arrow(zoom.to_duckdb(con)), zoom.read())


def test_duckdb_reads_a_source_without_a_url(fixtures, con):
    for _, make in _no_url_sources(fixtures):
        assert_same_rows_any_order(_arrow(make().to_duckdb(con)), make().read())


def test_duckdb_relation_can_be_queried_again(bam, con):
    rel = bam.to_duckdb(con)
    n = bam.read().num_rows
    assert rel.aggregate("count(*)").fetchall() == [(n,)]
    assert rel.aggregate("count(*)").fetchall() == [(n,)]


def test_duckdb_name_is_a_view_that_can_be_replaced(bam, con):
    # The relations are dropped at once, and the names still work.
    bam.to_duckdb(con, "my reads")
    gc.collect()
    n = bam.read().num_rows
    assert count(con, 'SELECT count(*) FROM "my reads"') == n
    assert count(con, 'SELECT count(*) FROM "my reads"') == n
    chr1 = bam.with_regions("chr1")
    chr1.to_duckdb(con, "my reads")
    assert count(con, 'SELECT count(*) FROM "my reads"') == chr1.read().num_rows < n


def test_duckdb_default_connection(bam):
    bam.to_duckdb(name="oxbow_test_reads")
    try:
        rel = duckdb.sql("SELECT count(*) FROM oxbow_test_reads")
        assert cast("Any", rel).fetchall() == [(bam.read().num_rows,)]
    finally:
        duckdb.unregister("oxbow_test_reads")


def test_duckdb_reads_only_the_columns_of_the_query(bam, con, scanned):
    bam.to_duckdb(con, "reads")
    assert scanned == []
    con.sql("SELECT start FROM reads WHERE chrom = 'chr1'").fetchall()
    (columns,) = scanned
    assert columns is not None and set(columns) == {"chrom", "start"}


@pytest.mark.parametrize(
    "cls, path",
    [(ox.BamFile, "partition/multi.bam"), (ox.VcfFile, "partition/multi.vcf.gz")],
)
def test_duckdb_filter(fixtures, con, cls, path):
    reader = cls(fixtures / path)
    reader.to_duckdb(con, "records")
    got = _arrow(con.sql("SELECT * FROM records WHERE chrom = 'c1' AND start >= 50000"))
    whole = reader.read()
    want = whole.filter((pc.field("chrom") == "c1") & (pc.field("start") >= 50_000))
    assert want.num_rows > 0
    assert_same_rows_any_order(got, want)


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_duckdb_filter_on_a_column_that_is_not_selected(fixtures, con, case):
    reader = case.make(fixtures)
    reader.to_duckdb(con, "records")
    read = decoded(reader.read())
    used = "start" if "start" in read.column_names else "sequence"
    values = sorted(v for v in read[used].to_pylist() if v is not None)
    value: Any = values[len(values) // 2]
    want = read.filter(pc.field(used) > value)
    selected = read.column_names[0]
    assert selected != used
    literal = f"'{value}'" if isinstance(value, str) else str(value)
    where = f"FROM records WHERE {used} > {literal}"
    assert count(con, f"SELECT count(*) {where}") == want.num_rows
    got = _arrow(con.sql(f'SELECT "{selected}" {where}'))
    assert Counter(got[selected].to_pylist()) == Counter(want[selected].to_pylist())


def test_duckdb_filter_on_a_nested_field_and_an_odd_name(fixtures, con):
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz", info_fields=["DP"])
    vcf.to_duckdb(con, "calls")
    depths = [row["DP"] for row in vcf.read()["info"].to_pylist()]
    want = sum(d is not None and d > 50 for d in depths)
    assert count(con, "SELECT count(chrom) FROM calls WHERE info.DP > 50") == want > 0
    bed = ox.BedFile(fixtures / "sample.bed.gz", bed_schema="bed6+3")
    bed.to_duckdb(con, "intervals")
    values = bed.read()["BED6+1"].to_pylist()
    want = sum(v is not None and v > "2000000" for v in values)
    sql = """SELECT count(chrom) FROM intervals WHERE "BED6+1" > '2000000'"""
    assert count(con, sql) == want > 0


def test_duckdb_scanner_applies_a_filter(bam):
    # DuckDB 1 lists the filter's column with the others; DuckDB 2 may not.
    keep = pc.field("chrom") == "chr1"
    want = bam.with_regions("chr1").read().num_rows
    for columns in (["name", "chrom"], ["name"], None):
        table = _duckdb._Records(bam).scanner(columns, keep).to_table()
        assert table.num_rows == want
        assert table.column_names == (columns or bam.columns)


def test_duckdb_reads_what_is_declared(fixtures, con):
    bam = ox.BamFile(fixtures / "partition" / "multi.bam")
    for declared in (
        bam.with_regions(["c1:1-20000", "c2"]).with_partitions(3),
        bam.with_partitions(2).partition(0),
        bam.with_regions(ox.unplaced()),
        bam.with_regions([]),
    ):
        want = declared.read()
        assert_same_rows_any_order(_arrow(declared.to_duckdb(con)), want)


def test_duckdb_without_the_package(bam, monkeypatch):
    # None in sys.modules makes the import raise ImportError.
    monkeypatch.setitem(sys.modules, "duckdb", None)
    with pytest.raises(ImportError, match="duckdb package"):
        bam.to_duckdb()


# DataFusion, with a stub of oxbow_datafusion.


class StubProvider:
    """What the stub ``open_table`` returns: a DataFusion table provider."""

    def __init__(self, kwargs: dict[str, Any]):
        self.kwargs = kwargs

    def __datafusion_table_provider__(self) -> object:
        return self


class StubContext:
    """A stand-in for a DataFusion SessionContext."""

    def __init__(self) -> None:
        self.tables: dict[str, object] = {}

    def register_table(self, name: str, table: object, /) -> None:
        self.tables[name] = table


@pytest.fixture
def datafusion_calls(monkeypatch) -> list[dict[str, Any]]:
    """A stub ``oxbow_datafusion`` module in ``sys.modules``. Each call of
    its ``open_table`` is recorded, by its keyword arguments, in the list
    that this fixture gives."""
    calls: list[dict[str, Any]] = []
    module = types.ModuleType("oxbow_datafusion")

    def open_table(**kwargs: Any) -> StubProvider:
        calls.append(kwargs)
        return StubProvider(kwargs)

    module.__dict__["open_table"] = open_table
    monkeypatch.setitem(sys.modules, "oxbow_datafusion", module)
    return calls


@pytest.mark.parametrize("case", ENGINE_CASES, ids=ids(ENGINE_CASES))
def test_datafusion_opens_the_file_as_it_was_opened(fixtures, datafusion_calls, case):
    reader = case.make(fixtures)
    provider = reader.to_datafusion()
    (kwargs,) = datafusion_calls
    assert isinstance(provider, StubProvider) and provider.kwargs is kwargs
    expected = {
        "url": str(fixtures / case.path),
        "index": expected_index(fixtures, case),
        "gzi": "none",
        "storage_options": None,
        "credentials": None,
        "min_partition_bytes": None,
        "partitions": None,
        "regions": None,
        "kind": KIND[type(reader)],
        "options": reader._engine_args()["options"],
    }
    if not isinstance(reader, ox.FastaFile):
        # FASTA's records keep the engine's own batch size.
        expected["batch_size"] = reader.batch_size
    assert kwargs == expected
    assert json.loads(kwargs["options"]) == reader._options


def test_datafusion_names_the_gzi_of_a_bgzipped_fasta(fixtures, datafusion_calls):
    path = fixtures / "partition" / "multi.fa.gz"
    ox.FastaFile(path).to_datafusion()
    (kwargs,) = datafusion_calls
    assert kwargs["index"] == f"{path}.fai"
    assert kwargs["gzi"] == f"{path}.gzi"


def test_datafusion_of_a_zoom_level(fixtures, datafusion_calls):
    ox.BigWigFile(fixtures / "sample.bw").zoom(1).to_datafusion()
    (kwargs,) = datafusion_calls
    assert kwargs["kind"] == "bbi"
    assert json.loads(kwargs["options"]) == {"zoom": 1}


def test_datafusion_passes_the_declarations(bam, datafusion_calls):
    bam.with_regions(REGIONS).with_partitions(3, min_bytes=10).to_datafusion()
    (kwargs,) = datafusion_calls
    # The intervals, which open_table reads as with_regions does (UR-O4).
    assert kwargs["regions"] == REGIONS_INTERVALS
    assert kwargs["partitions"] == 3
    assert kwargs["min_partition_bytes"] == 10


def test_datafusion_passes_storage_options_and_credentials(bam, datafusion_calls):
    def credentials() -> tuple[dict[str, str], float | None]:
        return {"aws_access_key_id": "a"}, None

    options = {"region": "us-east-1"}
    bam.to_datafusion(storage_options=options, credentials=credentials)
    bam.to_datafusion(credentials="chain")
    first, second = datafusion_calls
    assert first["storage_options"] is options
    assert first["credentials"] is credentials
    assert second["storage_options"] is None
    assert second["credentials"] == "chain"


def test_datafusion_registers_the_table_under_a_name(bam, datafusion_calls):
    ctx = StubContext()
    provider = bam.to_datafusion(ctx, "reads")
    assert ctx.tables == {"reads": provider}
    with pytest.raises(ValueError, match="give a name"):
        bam.to_datafusion(StubContext())


def test_datafusion_reads_an_fsspec_url(fixtures, datafusion_calls):
    fsspec = pytest.importorskip("fsspec")
    fs = fsspec.filesystem("memory")
    fs.pipe("/engines/sample.bam", (fixtures / "sample.bam").read_bytes())
    fs.pipe("/engines/sample.bam.bai", (fixtures / "sample.bam.bai").read_bytes())
    try:
        ox.BamFile("memory://engines/sample.bam").to_datafusion()
    finally:
        fs.rm("/engines", recursive=True)
    (kwargs,) = datafusion_calls
    assert kwargs["url"] == "memory:///engines/sample.bam"
    assert kwargs["index"] == "memory:///engines/sample.bam.bai"


def test_datafusion_refuses_a_source_without_a_url(fixtures, datafusion_calls):
    for _, make in _no_url_sources(fixtures):
        with pytest.raises(ValueError, match="has no path or URL for DataFusion"):
            make().to_datafusion()
    assert datafusion_calls == []


def test_datafusion_without_the_package(bam, monkeypatch):
    # None in sys.modules makes the import raise ImportError.
    monkeypatch.setitem(sys.modules, "oxbow_datafusion", None)
    with pytest.raises(ImportError, match="oxbow-datafusion"):
        bam.to_datafusion()


def test_datafusion_counts_the_rows_of_a_bam(bam):
    datafusion = pytest.importorskip("datafusion")
    pytest.importorskip("oxbow_datafusion")
    ctx = datafusion.SessionContext()
    bam.to_datafusion(ctx, "reads")
    got = ctx.sql("SELECT count(*) AS n FROM reads").to_pydict()
    assert got == {"n": [bam.read().num_rows]}


# The keywords of the conversions (contract section 4): the eager ones
# take columns, batch_size and limit; the lazy ones take batch_size; the
# engine-specific keywords come after these.

CONVERSIONS = {
    "to_pandas": ([], ["columns", "batch_size", "limit"]),
    "to_polars": (["lazy"], ["columns", "batch_size", "limit", "threads"]),
    "to_dask": ([], ["batch_size"]),
    "to_duckdb": (["con", "name"], []),
    "to_datafusion": (["ctx", "name"], ["storage_options", "credentials"]),
}

FORMAT_CLASSES = [*KIND, ox.BbiZoom]


@pytest.mark.parametrize("cls", FORMAT_CLASSES, ids=lambda c: c.__name__)
@pytest.mark.parametrize("method", list(CONVERSIONS))
def test_conversion_keywords(cls, method):
    positional, keywords = CONVERSIONS[method]
    params = list(inspect.signature(getattr(cls, method)).parameters.values())
    assert params[0].name == "self"
    got_positional = [
        p.name for p in params[1:] if p.kind is inspect.Parameter.POSITIONAL_OR_KEYWORD
    ]
    got_keywords = [p.name for p in params if p.kind is inspect.Parameter.KEYWORD_ONLY]
    assert got_positional == positional
    assert got_keywords == keywords
    assert len(params) == 1 + len(positional) + len(keywords)
    for p in params[1:]:
        if p.name == "lazy":
            assert p.default is False
        else:
            assert p.default is None, p.name
