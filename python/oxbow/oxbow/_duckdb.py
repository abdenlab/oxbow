"""A data source as a DuckDB relation, through Arrow.

DuckDB is given a PyArrow dataset that starts a new scan of the file for
each query, with the columns that the query uses.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import pyarrow as pa
import pyarrow.dataset as ds

if TYPE_CHECKING:
    from collections.abc import Sequence

    import duckdb

    from ._base import DataSource


class _Records(ds.Dataset):
    """The declared records of a data source, as DuckDB scans them: it reads
    ``schema``, and calls ``scanner`` once for each query."""

    def __init__(self, table: DataSource) -> None:
        # Not super().__init__(), which refuses to make a Dataset. DuckDB
        # calls nothing that needs the C++ object behind one.
        self._table = table

    @property
    def schema(self) -> pa.Schema:
        return self._table.schema

    def scanner(  # pyright: ignore[reportIncompatibleMethodOverride] -- only what DuckDB passes
        self,
        columns: Sequence[str] | None = None,
        filter: ds.Expression | None = None,
        **_: Any,
    ) -> ds.Scanner:
        # DuckDB does not apply a filter that it passes again, so it is
        # applied here. Its columns are read too: DuckDB 2 leaves them out of
        # ``columns`` when the query does not select them.
        names = None if columns is None else list(columns)
        read = names
        if names is not None and filter is not None:
            read = names + [n for n in self._filtered(filter) if n not in names]
        reader = self._table.scan(columns=read)
        return ds.Scanner.from_batches(reader, columns=names, filter=filter)

    def _filtered(self, filter: ds.Expression) -> list[str]:
        """The columns that ``filter`` may use: those whose name is in its
        text, since PyArrow does not list an expression's columns. A name
        that is there by chance is only read for nothing."""
        text = str(filter)
        return [name for name in self.schema.names if name in text]


def relation(
    table: DataSource,
    con: duckdb.DuckDBPyConnection | None = None,
    name: str | None = None,
) -> duckdb.DuckDBPyRelation:
    """``table`` as a DuckDB relation (see the module's docstring)."""
    try:
        import duckdb
    except ImportError as e:
        raise ImportError("to_duckdb needs the duckdb package") from e
    if con is None:
        con = duckdb.default_connection()
    records = _Records(table)
    if name is None:
        return con.from_arrow(records)
    con.register(name, records)
    return con.view(name)
