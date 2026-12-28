"""A data source of the Python package as a relation of this extension.

The tests use this. The package's own ``to_duckdb`` gives DuckDB the records
through Arrow, and does not use the extension. The extension uses the unstable
part of DuckDB's C API, so it loads only in DuckDB 2.0.1, and only in a
connection that allows unsigned extensions. Build it
with ``make_extension.py``, and give its path as ``extension=`` or in the
``OXBOW_DUCKDB_EXTENSION`` environment variable.

The relation reads the file through the extension's table function
(``read_bam`` and the others), with the same path, options and index as
the data source. DuckDB pushes filters on ``chrom``, ``start`` and ``end``
and the query's columns into the read, and scans the file in parallel.
"""

from __future__ import annotations

import os
import threading
from typing import TYPE_CHECKING, cast, overload

from oxbow._base import _source_url

if TYPE_CHECKING:
    from oxbow._base import DataSource
    from oxbow.bbi import _Bbi
    from oxbow.io import Source

DUCKDB_VERSION = "2.0.1"
ENVIRONMENT = "OXBOW_DUCKDB_EXTENSION"

# The connection used when none is given, made on first use.
_SHARED = None
_SHARED_LOCK = threading.Lock()

# The companions that each function takes as named parameters.
_COMPANIONS = {
    "read_bigwig": (),
    "read_bigbed": (),
    "read_fastq": (),
    "read_fasta": ("index", "gzi"),
}


def _quote(text: str) -> str:
    """``text`` as an SQL string literal."""
    return "'" + text.replace("'", "''") + "'"


def _identifier(name: str) -> str:
    """``name`` as an SQL identifier."""
    return '"' + name.replace('"', '""') + '"'


@overload
def _url(source: Source, what: str) -> str: ...


@overload
def _url(source: Source | None, what: str) -> str | None: ...


def _url(source: Source | None, what: str) -> str | None:
    return _source_url(source, what, "DuckDB")


def _intervals(regions: list[tuple[str, int, int | None]]) -> str:
    """``regions`` as the SQL list that ``regions :=`` takes: one
    ``{'chrom': ..., 'start': ..., 'end': ...}`` struct per interval,
    0-based and half-open, with NULL for an open end."""
    items = [
        f"{{'chrom': {_quote(chrom)}, 'start': {int(start)}, "
        f"'end': {'NULL' if end is None else int(end)}}}"
        for chrom, start, end in regions
    ]
    return "[" + ", ".join(items) + "]"


def _call(
    table: DataSource,
    min_partition_bytes: int | None,
    partitions: int | None = None,
    regions: list[tuple[str, int, int | None]] | None = None,
) -> str:
    """The table function call that reads ``table`` as it was opened: the
    same path, options and companions."""
    args = table._engine_args()
    kind = args["kind"]
    # A bbi file's function is named by its kind, bigWig or bigBed. Only a
    # bigWig, bigBed or zoom level data source (a _Bbi) has the bbi format.
    if kind == "bbi":
        kind = cast("_Bbi", table)._file.kind()
    function = f"read_{kind}"
    options = args["options"]
    path = _url(table._source, "file")
    named = {"options": _quote(options)}
    companions = _COMPANIONS.get(function, ("index",))
    # The companions this data source found, or "none" when it found none,
    # so that DuckDB does not look again and cannot find others.
    if "index" in companions:
        named["index"] = _quote(_url(table._index, "index") or "none")
    if "gzi" in companions:
        named["gzi"] = _quote(_url(args.get("gzi"), ".gzi") or "none")
    if "batch_size" in args:
        named["batch_size"] = str(int(args["batch_size"]))
    if min_partition_bytes is not None:
        named["min_partition_bytes"] = str(int(min_partition_bytes))
    if partitions is not None:
        named["partitions"] = str(int(partitions))
    if regions is not None:
        named["regions"] = _intervals(regions)
    params = [_quote(path)] + [f"{k} := {v}" for k, v in named.items()]
    return f"{function}({', '.join(params)})"


def _has_extension(con) -> bool:
    # A query read to its end, which leaves no result open on the
    # connection (DuckDB 2.0 keeps an execute() result open until then).
    rows = con.sql(
        "SELECT count(*) FROM duckdb_functions() WHERE function_name = 'read_bam'"
    ).fetchall()
    return bool(rows[0][0])


def _load(con, extension) -> None:
    """Load the extension into ``con``, unless it is loaded already."""
    if _has_extension(con):
        return
    path = extension or os.environ.get(ENVIRONMENT)
    if not path:
        raise RuntimeError(
            "to_duckdb needs the oxbow DuckDB extension: build it with "
            "crates/oxbow-duckdb/make_extension.py, and pass its path as "
            f"extension= or set {ENVIRONMENT}"
        )
    path = os.fspath(path)
    if not os.path.exists(path):
        raise FileNotFoundError(f"no DuckDB extension at {path}")
    import duckdb

    try:
        con.execute(f"LOAD {_quote(path)}")
    except duckdb.Error as e:
        if "unsigned" in str(e).lower() or "signature" in str(e).lower():
            raise RuntimeError(
                "the oxbow DuckDB extension is unsigned, so DuckDB loads it only in a "
                "connection made with unsigned extensions allowed: "
                'duckdb.connect(config={"allow_unsigned_extensions": "true"})'
            ) from e
        raise


def _shared(extension):
    """The connection used when none is given."""
    global _SHARED
    import duckdb

    with _SHARED_LOCK:
        if _SHARED is None:
            con = duckdb.connect(config={"allow_unsigned_extensions": "true"})
            _load(con, extension)
            _SHARED = con
        return _SHARED


def relation(
    table,
    con=None,
    name=None,
    *,
    extension=None,
    min_partition_bytes=None,
    partitions=None,
    regions=None,
):
    """``table`` as a DuckDB relation (see the module's docstring)."""
    try:
        import duckdb
    except ImportError as e:
        raise ImportError("to_duckdb needs the duckdb package") from e
    if duckdb.__version__ != DUCKDB_VERSION:
        raise RuntimeError(
            f"the oxbow DuckDB extension is experimental and loads only in DuckDB "
            f"{DUCKDB_VERSION}; this is DuckDB {duckdb.__version__}"
        )
    # Build the call first, so that a source without a path fails before
    # anything is loaded.
    call = _call(table, min_partition_bytes, partitions, regions)
    if con is None:
        con = _shared(extension)
    else:
        _load(con, extension)
    if name is None:
        return con.sql(f"SELECT * FROM {call}")
    con.execute(
        f"CREATE OR REPLACE TEMP VIEW {_identifier(name)} AS SELECT * FROM {call}"
    )
    return con.sql(f"SELECT * FROM {_identifier(name)}")


def to_duckdb(table: DataSource, con=None, name=None, *, extension=None):
    """``table`` as a relation of the extension, with its declarations."""
    return relation(
        table, con, name, extension=extension, **table._engine_declarations("DuckDB")
    )
