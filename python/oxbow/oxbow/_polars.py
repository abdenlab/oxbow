"""A file as a Polars LazyFrame, through Polars' IO plugin.

Polars hands the plugin the columns the query needs, its predicate, a row
limit and a batch size. The columns become the scan's selection. The
predicate's bounds on ``chrom``, ``start`` and ``end`` become a region,
so that an indexed file reads only the loci the predicate can keep; the
predicate is still applied to every batch, since the region holds every
row the predicate keeps but may hold others. The limit becomes the scan's
limit. Polars' limit counts the source's first rows, before the
predicate, so a query that has both is not narrowed to a region.

A query without a limit whose plan has several partitions is read on a
pool of threads, and its batches come out in partition order, which is
file order for a coordinate-sorted file.
"""

from __future__ import annotations

import json
import os
import queue
import threading
from collections import deque
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from typing import cast

import pyarrow as pa

from ._regions import Unplaced

# Polars' comparison operators, as the core names them, and with the
# sides swapped (`10 > end` is `end < 10`).
_CMP = {"Lt": "lt", "LtEq": "le", "Gt": "gt", "GtEq": "ge", "Eq": "eq"}
_SWAPPED = {"Lt": "Gt", "LtEq": "GtEq", "Gt": "Lt", "GtEq": "LtEq", "Eq": "Eq"}
_LOCUS = ("chrom", "start", "end")


def _column(node) -> str | None:
    """The locus column a node reads, seeing through casts."""
    if not isinstance(node, dict):
        return None
    if "Column" in node:
        return node["Column"] if node["Column"] in _LOCUS else None
    if "Cast" in node:
        return _column(node["Cast"].get("expr"))
    return None


def _literal(node):
    """An integer or string literal, or None."""
    if not isinstance(node, dict) or "Literal" not in node:
        return None
    lit = node["Literal"]
    for kind in ("Scalar", "Dyn"):
        value = lit.get(kind) if isinstance(lit, dict) else None
        if isinstance(value, dict) and len(value) == 1:
            ((name, v),) = value.items()
            if name == "String" and isinstance(v, str):
                return v
            if (
                (name == "Int" or name.startswith(("Int", "UInt")))
                and isinstance(v, int)
                and not isinstance(v, bool)
            ):
                return v
    return None


def _compare(column: str, op: str, value):
    if column == "chrom":
        return {"chrom": [value]} if op == "Eq" and isinstance(value, str) else "any"
    if isinstance(value, int) and op in _CMP:
        return {column: [_CMP[op], value]}
    return "any"


def _translate(node):
    """The core's locus predicate (``oxbow::locus::LocusPredicate``) for a
    node of Polars' expression tree. What it does not understand allows
    any row, which only costs pruning."""
    if not isinstance(node, dict):
        return "any"
    if "BinaryExpr" in node:
        b = node["BinaryExpr"]
        op = b.get("op")
        if op in ("And", "LogicalAnd"):
            return {"and": [_translate(b["left"]), _translate(b["right"])]}
        if op in ("Or", "LogicalOr"):
            return {"or": [_translate(b["left"]), _translate(b["right"])]}
        if op in _SWAPPED:
            column, value = _column(b["left"]), _literal(b["right"])
            if column is None:
                column, value, op = (
                    _column(b["right"]),
                    _literal(b["left"]),
                    _SWAPPED[op],
                )
            if column is not None and value is not None:
                return _compare(column, op, value)
        return "any"
    if "Function" in node:
        f = node["Function"]
        between = f.get("function", {}).get("Boolean", {})
        if isinstance(between, dict) and "IsBetween" in between:
            inputs = f.get("input", [])
            if len(inputs) == 3:
                column, lo, hi = (
                    _column(inputs[0]),
                    _literal(inputs[1]),
                    _literal(inputs[2]),
                )
                if (
                    column in ("start", "end")
                    and isinstance(lo, int)
                    and isinstance(hi, int)
                ):
                    closed = between["IsBetween"].get("closed", "Both")
                    low = "ge" if closed in ("Both", "Left") else "gt"
                    high = "le" if closed in ("Both", "Right") else "lt"
                    return {"and": [{column: [low, lo]}, {column: [high, hi]}]}
        return "any"
    return "any"


def locus_predicate(expr) -> str:
    """The core's locus predicate for a Polars expression, as JSON."""
    try:
        tree = json.loads(expr.meta.serialize(format="json"))
    # Any failure to serialize only costs pruning: the filter is still
    # applied to every batch.
    except Exception:  # noqa: BLE001
        return '"any"'
    return json.dumps(_translate(tree))


# Partitions aim at about this many compressed bytes, so that a small file
# or a narrow region stays one sequential stream.
PARTITION_BYTES = 16 << 20
# Batches each partition in flight may decode ahead of the consumer.
_AHEAD = 4
_END = object()


def _plan(table, query, n: int, min_bytes: int = 0) -> list:
    """The partitions of a query, planned leniently: a table that cannot
    read a region by locus reads it whole, and the predicate does the
    rest."""
    options = {
        "n": n,
        "min_partition_bytes": min_bytes,
        "exact": False,
        "file_size": table._source.size,
    }
    return table._core.plan(
        json.dumps(query), json.dumps(options), table._source.read_ranges
    )


def _batches(
    table, query, columns, batch_size, limit, threads: int
) -> Iterator[pa.RecordBatch]:
    """The batches of a query, in order. Without a limit, a query whose
    plan has several partitions is read on ``threads`` threads, and its
    batches come out in partition order. The partitions are those the data
    source's ``with_partitions`` declares, or else of about
    ``PARTITION_BYTES`` each. Otherwise every record is one whole-file
    scan, in file order, and a region is one partition."""
    parts = None
    if limit is None and threads > 1:
        n, min_bytes = table._default_partitioning(PARTITION_BYTES)
        parts = _plan(table, query, n=n, min_bytes=min_bytes)
        if len(parts) > 1:
            yield from _parallel(table, parts, columns, batch_size, threads)
            return
    if query is None:
        yield from table._scan_query(None, columns, batch_size, limit)
        return
    # A query with a region plans at most `n` partitions, so with `n=1`
    # one partition holds every part, and a limit counts across them.
    planned = parts if parts is not None else _plan(table, query, n=1)
    for partition in planned:
        yield from table._scan_partition(partition, columns, batch_size, limit)


def _parallel(
    table, partitions: list, columns, batch_size, threads: int
) -> Iterator[pa.RecordBatch]:
    """The partitions read on a pool of threads, at most ``threads`` at a
    time, each into a queue of ``_AHEAD`` batches that the generator drains
    in partition order. The scans release the GIL while they decode, so
    the threads decode in parallel. When the generator is closed early,
    the threads stop."""
    stop = threading.Event()

    def put(q: queue.Queue, item) -> bool:
        while not stop.is_set():
            try:
                q.put(item, timeout=0.05)
                return True
            except queue.Full:
                pass
        return False

    def work(partition, q: queue.Queue) -> None:
        try:
            for batch in table._scan_partition(partition, columns, batch_size, None):
                if not put(q, batch):
                    return
            put(q, _END)
        # Any error, forwarded to the consumer, which raises it there.
        except BaseException as e:  # noqa: BLE001
            put(q, e)

    pool = ThreadPoolExecutor(
        max_workers=min(threads, len(partitions)), thread_name_prefix="oxbow-polars"
    )
    waiting = iter(partitions)
    in_flight: deque[queue.Queue] = deque()

    def start() -> None:
        partition = next(waiting, None)
        if partition is not None:
            q: queue.Queue = queue.Queue(_AHEAD)
            pool.submit(work, partition, q)
            in_flight.append(q)

    try:
        for _ in range(threads):
            start()
        while in_flight:
            item = in_flight[0].get()
            if item is _END:
                in_flight.popleft()
                start()
            elif isinstance(item, BaseException):
                raise item
            else:
                yield item
    finally:
        stop.set()
        pool.shutdown(wait=True, cancel_futures=True)


def lazy_frame(table, batch_size: int | None = None, threads: int | None = None):
    """``table`` as a Polars LazyFrame (see the module's docstring)."""
    import polars as pl
    from polars.io.plugins import register_io_source

    workers = threads if threads is not None else (os.cpu_count() or 1)
    arrow_schema = table.schema
    # A pa.Table always gives a DataFrame; pl.DataFrame(table) would
    # rechunk.
    polars_schema = cast(
        "pl.DataFrame", pl.from_arrow(arrow_schema.empty_table())
    ).schema

    def frame(batch: pa.RecordBatch, with_columns, predicate) -> pl.DataFrame:
        # As above: a DataFrame, and from_arrow keeps the batch's chunks.
        df = cast("pl.DataFrame", pl.from_arrow(pa.Table.from_batches([batch])))
        if predicate is not None:
            df = df.filter(predicate)
        if with_columns is not None:
            df = df.select(with_columns)
        return df

    def batches(with_columns, predicate, n_rows, size) -> Iterator[pl.DataFrame]:
        columns = list(with_columns) if with_columns is not None else None
        if predicate is not None and columns is not None:
            # The predicate may read columns the query does not return.
            columns += [
                c
                for c in predicate.meta.root_names()
                if c not in columns and c in arrow_schema.names
            ]
        if (
            table._partition is not None
            or isinstance(table._regions, Unplaced)
            or table._no_partitions is not None
        ):
            # One partition, the unplaced records, or a format that makes no
            # partitions (CRAM): a serial read, through the format's own
            # scan.
            reader = table.scan(
                columns=columns, batch_size=size or batch_size, limit=n_rows
            )
            for batch in reader:
                yield frame(batch, with_columns, predicate)
            return
        # Declared regions are read as declared, and the predicate is
        # applied to their rows. Without them, the predicate's bounds on the
        # locus give a region. `n_rows` counts the file's first rows, before
        # the predicate (Polars passes both only for a limit taken before a
        # filter). Narrowing to a region would change which rows are first,
        # so a region is used only without a limit.
        query = table._core_query()
        if query is None and predicate is not None and n_rows is None:
            loci = table._core.loci(locus_predicate(predicate))
            if loci is not None:
                if not loci:
                    return
                query = {"union": [list(i) for i in loci]}
        for batch in _batches(
            table, query, columns, size or batch_size, n_rows, workers
        ):
            yield frame(batch, with_columns, predicate)

    return register_io_source(io_source=batches, schema=polars_schema)
