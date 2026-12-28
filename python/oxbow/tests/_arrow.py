"""Typed access to Arrow results, for tests that pyright checks.

pyarrow-stubs type a field's type as ``DataType`` and each item of
``to_pylist()`` as ``Any | None``. These helpers check the narrower fact
the test relies on, so that the test reads the result as it did before.

Import it from a test module as ``from _arrow import pylist, struct_type``.

It also holds ``assert_same_rows``, which compares two tables by their rows
and schema, whatever their chunks and dictionaries.
"""

from __future__ import annotations

from typing import Any, cast

import pyarrow as pa


def struct_type(schema: pa.Schema, name: str) -> pa.StructType:
    """The type of the column `name`, which must be a struct."""
    typ = schema.field(name).type
    assert isinstance(typ, pa.StructType), typ
    return typ


def pylist(column: pa.Array[Any] | pa.ChunkedArray[Any]) -> list[Any]:
    """``column.to_pylist()``, unchanged.

    The stubs type each item as ``Any | None``. The callers read columns
    whose items the test expects to be set, and a None fails the test.
    """
    return cast("list[Any]", column.to_pylist())


def plain_type(t: pa.DataType) -> pa.DataType:
    """``t`` with every dictionary type, at any depth, replaced by its value
    type."""
    # The stubs make these types generic, and isinstance leaves their
    # parameters unknown, so each branch names them.
    if isinstance(t, pa.DictionaryType):
        d = cast("pa.DictionaryType[Any, Any, Any]", t)
        return plain_type(d.value_type)
    if isinstance(t, pa.StructType):
        return pa.struct([f.with_type(plain_type(f.type)) for f in t])
    if isinstance(t, pa.LargeListType):
        ll = cast("pa.LargeListType[Any]", t)
        return pa.large_list(ll.value_field.with_type(plain_type(ll.value_type)))
    if isinstance(t, pa.ListType):
        li = cast("pa.ListType[Any]", t)
        return pa.list_(li.value_field.with_type(plain_type(li.value_type)))
    if isinstance(t, pa.MapType):
        m = cast("pa.MapType[Any, Any, Any]", t)
        return pa.map_(
            plain_type(m.key_type), m.item_field.with_type(plain_type(m.item_type))
        )
    return t


def decoded(table: pa.Table) -> pa.Table:
    """``table`` with its dictionaries decoded.

    Two reads of the same rows can build different dictionaries, for example
    one per batch, and ``Table.equals`` counts that as a difference.
    """
    return table.cast(
        pa.schema([f.with_type(plain_type(f.type)) for f in table.schema])
    )


def assert_same_rows(a: pa.Table, b: pa.Table, *, check_metadata: bool = True) -> None:
    """Assert that ``a`` and ``b`` have the same schema and the same rows.

    The schemas must be equal, with their metadata when ``check_metadata``
    is true, so a column that is a dictionary on one side must be one on the
    other. The rows are compared with the dictionaries decoded, so the two
    tables may be chunked differently and have different dictionaries. Use
    it when the two sides come from different read paths; when both take
    the same path, ``Table.equals`` is the stricter check.
    """
    assert a.schema.equals(b.schema, check_metadata=check_metadata), (
        f"the schemas differ:\n{a.schema}\n---\n{b.schema}"
    )
    assert a.num_rows == b.num_rows, f"{a.num_rows} rows against {b.num_rows}"
    da, db = decoded(a), decoded(b)
    if da.equals(db):
        return
    for name in da.column_names:
        xs, ys = pylist(da.column(name)), pylist(db.column(name))
        row = next(
            (i for i, (x, y) in enumerate(zip(xs, ys, strict=True)) if x != y), None
        )
        if row is not None:
            raise AssertionError(
                f"column {name!r} differs first at row {row}: "
                f"{xs[row]!r} != {ys[row]!r}"
            )
    raise AssertionError("the tables differ, though each column has equal values")
