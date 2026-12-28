"""Regions and partitions.

A region is one interval or a union of intervals. Reading a region gives
every record that intersects it, each once, in file order.

:func:`union` builds a region from intervals in the forms that users
already have them in: region strings, ``(chrom, start, end)`` tuples,
other regions, and Arrow tables or data frames with ``chrom``, ``start``
and ``end`` columns.

A data source declares what it reads with ``with_regions()``, which takes
the same forms as :func:`union`, or a list of them, and reads their union.
A partition is one piece of a plan for that declaration, for one worker:
a data source's ``partition(i)`` reads it.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Iterator, Mapping
from typing import TYPE_CHECKING, Any, NoReturn, Protocol, TypeAlias, TypeVar

import pyarrow as pa

from . import _core
from ._types import Interval, TableLike

if TYPE_CHECKING:
    from typing_extensions import TypeIs

# An interval as a Region keeps it: contig, 0-based start, and end
# (exclusive), or None for the contig's end, resolved against a file by the
# core when the region is read. This is the normalized form, with plain
# ints; oxbow.typing.Interval is the input form that users write.
_Span = tuple[str, int, "int | None"]


# Added to the core's TypeError for a tuple that is not one interval (UR-O8).
_TUPLE_HINT = (
    "a tuple is one (chrom, start, end) interval; a collection of regions "
    "is a list, a table or a Region"
)


def _interval_of_tuple(item: tuple[object, ...]) -> _Span:
    """The one interval of a ``(chrom, start, end)`` tuple. A tuple is
    always one interval, never a collection (UR-O8), so a tuple that is not
    one raises TypeError and says what a collection is."""
    try:
        return _core.region(item)
    except TypeError as e:
        raise TypeError(f"{e}; {_TUPLE_HINT}") from None


def _is_table(item: object) -> TypeIs[TableLike]:
    """Whether ``item`` is a table of intervals: anything ``pa.table()``
    accepts, such as an Arrow table, a data frame or a mapping of columns."""
    return (
        isinstance(item, (pa.Table, pa.RecordBatch, Mapping))
        or hasattr(item, "__arrow_c_stream__")
        or hasattr(item, "__dataframe__")
    )


def _intervals(item) -> list[_Span]:
    """The intervals of one argument to ``union``."""
    if isinstance(item, Region):
        return list(item._intervals)
    # The unplaced records are declared on their own (UR-O2).
    if isinstance(item, Unplaced):
        raise TypeError(
            "ox.unplaced() is passed to with_regions on its own, not as an item of a list or a union; read the unplaced records separately"
        )
    if isinstance(item, str) and item == "*":
        raise ValueError(
            'the unplaced records are declared with ox.unplaced(), on its own, not "*"'
        )
    if isinstance(item, tuple):
        return [_interval_of_tuple(item)]
    if isinstance(item, str):
        return [_core.region(item)]
    if _is_table(item):
        # pyarrow-stubs leave out objects with __dataframe__ and mappings of
        # columns of any kind, which pa.table reads.
        return _core.table_intervals(pa.table(item))  # pyright: ignore[reportArgumentType, reportCallIssue] -- see above
    # bytes are iterable, as ints; refuse them before the iterable branch.
    if isinstance(item, (bytes, bytearray, memoryview)):
        raise TypeError(
            f"not a region: {type(item).__name__}; pass a region string as str, not bytes"
        )
    if hasattr(item, "__iter__"):
        return [i for x in item for i in _intervals(x)]
    raise TypeError(
        f"not a region: {type(item).__name__}; pass a region string, a (chrom, start, end) tuple, a region, or a table with chrom, start and end columns"
    )


def _merged(intervals: list[_Span]) -> tuple[_Span, ...]:
    """Sorted by contig name and start, with overlapping and adjacent
    intervals merged. An open end (``None``) runs past every start."""
    out: list[list] = []
    for chrom, start, end in sorted(intervals, key=lambda i: (i[0], i[1])):
        if end is not None and end <= start:
            continue
        if out and out[-1][0] == chrom and (out[-1][2] is None or start <= out[-1][2]):
            if out[-1][2] is not None:
                out[-1][2] = None if end is None else max(out[-1][2], end)
        else:
            out.append([chrom, start, end])
    return tuple((c, s, e) for c, s, e in out)


class Region:
    """One interval or a union of intervals.

    Reading a region returns every record that intersects any of its
    intervals, each once, in file order. Made by :func:`union`.

    The intervals are kept sorted by contig name and start, with
    overlapping and adjacent intervals merged, so two regions that cover
    the same bases are equal. An interval can run to the end of its
    contig, which is resolved against a file's contig lengths when the
    region is read.

    ``Region`` is a type, for ``isinstance`` and annotations; calling it
    raises ``TypeError``.
    """

    __slots__ = ("_intervals",)

    def __init__(self, *args: object, **kwargs: object) -> NoReturn:
        raise TypeError("make a Region with ox.union(...)")

    @classmethod
    def _of(cls, intervals: list[_Span]) -> Region:
        """The region of ``intervals``, merged."""
        region = object.__new__(cls)
        region._intervals = _merged(intervals)
        return region

    def __repr__(self) -> str:
        def show(i: _Span) -> str:
            chrom, start, end = i
            return (
                f"{chrom}:{start + 1:,}-"
                if end is None
                else f"{chrom}:{start + 1:,}-{end:,}"
            )

        return f"Region({', '.join(show(i) for i in self._intervals)})"

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Region) and self._intervals == other._intervals

    def __hash__(self) -> int:
        return hash(self._intervals)

    def __getstate__(self) -> tuple[_Span, ...]:
        return self._intervals

    def __setstate__(self, state: Iterable[_Span]) -> None:
        self._intervals = tuple(state)

    def to_arrow(self) -> pa.Table:
        """The intervals as a table.

        Returns
        -------
        pyarrow.Table
            The intervals' ``chrom``, ``start`` and ``end``, 0-based and
            half-open. ``end`` is null where an interval runs to the end of
            its contig.
        """
        chrom, start, end = zip(*self._intervals) if self._intervals else ((), (), ())
        return pa.table(
            {
                "chrom": pa.array(chrom, pa.string()),
                "start": pa.array(start, pa.int64()),
                "end": pa.array(end, pa.int64()),
            }
        )


def union(*items: RegionLike) -> Region:
    """Make one region from the union of intervals.

    Reading the region returns every record that intersects any of the
    intervals, each once, in file order.

    Parameters
    ----------
    *items
        The intervals. Each item is one of:

        * a region string: ``"chr1:10,001-11,000"``, 1-based and closed as
          samtools reads it; ``"chr1:10,001"``, which runs to the end of
          the contig; or ``"chr1"``, the whole contig. The start is at
          least 1, and the end is at least the start. The string is split
          at its first ``:``, so a contig name that contains ``:`` must be
          given as a tuple;
        * a ``(chrom, start, end)`` tuple, 0-based and half-open, where
          ``end`` can be None for the end of the contig. ``start`` and
          ``end`` are integers, NumPy's included, but not bools. The start
          is at least 0, and the end is at least the start;
        * another region;
        * a table of intervals: anything ``pa.table()`` accepts, such as
          an Arrow table, a data frame or a mapping of columns, with
          ``chrom``, ``start`` and ``end`` columns, 0-based and half-open.
          A BED file's records are one. A null ``end`` runs to the end of
          the contig. Each row is checked as a tuple is;
        * a list of any of these, or an iterator such as a generator.

        A tuple is always one interval, never a collection.

    Returns
    -------
    Region
        The union of the intervals, merged.

    Raises
    ------
    ValueError
        If a string is not a region, or a coordinate is out of range.
        If a table has no ``chrom``, ``start`` or ``end`` column, or its
        ``start`` is labeled 1-based. If a row of a table has a null
        ``chrom`` or ``start``, or a bad interval. The message names the
        row.
    TypeError
        If an item is of none of these forms. If a tuple does not have 3
        items, its chrom is not a string, or a coordinate is not an
        integer; the message says that a collection of regions is a list,
        a table or a region.

    Examples
    --------
    ::

        peaks = union(BedFile("peaks.bed.gz").read())
        bam.with_regions(peaks).read()
        bam.with_regions(union("chr1:1-10,000", ("chr2", 0, 5_000))).read()
    """
    return Region._of([i for item in items for i in _intervals(item)])


class Unplaced:
    """The unplaced unmapped records of an alignment file.

    These are the records with no position, which an index keeps after the
    placed ones. An ``Unplaced`` is made by :func:`unplaced`.
    """

    __slots__ = ()

    def __repr__(self) -> str:
        return "unplaced()"

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Unplaced)

    def __hash__(self) -> int:
        return hash("unplaced")

    def __reduce__(self) -> tuple[type[Unplaced], tuple[()]]:
        return (Unplaced, ())


_T_co = TypeVar("_T_co", covariant=True)


class _RegionList(Protocol[_T_co]):
    """A list of regions, as the types see it: an iterable with list's
    ``reverse`` method, which a tuple lacks. A tuple is always one interval
    (UR-O8), so ``Iterable`` would let a type checker pass a tuple of
    strings, such as ``("chr1", "chr2")``, that the runtime refuses."""

    def __iter__(self) -> Iterator[_T_co]: ...
    def reverse(self) -> None: ...


# One item of a collection of regions.
_RegionItem: TypeAlias = str | Interval | Region | TableLike

# The two aliases that name the classes above. They are here, rather than
# in oxbow._types, which imports no oxbow module; oxbow.typing re-exports
# and documents them. A collection is a list or an iterator, such as a
# generator; a tuple is not one (UR-O8).
RegionLike: TypeAlias = _RegionItem | _RegionList[_RegionItem] | Iterator[_RegionItem]

RegionDecl: TypeAlias = RegionLike | Unplaced | None


def unplaced() -> Unplaced:
    """Declare the unplaced unmapped records of an alignment file.

    The declaration is passed to ``with_regions``. The unplaced records are
    those with no position, which an index keeps after the placed ones.

    Returns
    -------
    Unplaced
        The declaration. Only an alignment file accepts it.

    Examples
    --------
    ::

        bam.with_regions(ox.unplaced()).read()
    """
    return Unplaced()


class Partition:
    """One piece of a plan, for one worker.

    A data source's ``partition(i)`` holds one, and reads only its parts.
    A partition pickles as plain data. A data source refuses a partition
    made from a file of another size.

    Attributes
    ----------
    parts : list
        The parts of the file that the partition reads, in order, as the
        core describes them.
    bytes : int
        The index's estimate of the partition's compressed size.
    file_size : int or None
        The size of the file that the partition was made from, when known.
    """

    __slots__ = ("bytes", "file_size", "parts")

    # The core's description of each part, as its planner gives it.
    parts: list[dict[str, Any]]
    bytes: int
    file_size: int | None

    def __init__(self, data: Mapping[str, Any], file_size: int | None) -> None:
        self.parts = data["parts"]
        self.bytes = data["bytes"]
        self.file_size = file_size

    def __repr__(self) -> str:
        return (
            f"Partition({len(self.parts)} parts, about {self.bytes:,} compressed bytes)"
        )

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Partition) and (
            self.parts,
            self.bytes,
            self.file_size,
        ) == (other.parts, other.bytes, other.file_size)

    def __getstate__(self) -> dict[str, Any]:
        return {"parts": self.parts, "bytes": self.bytes, "file_size": self.file_size}

    def __setstate__(self, state: Mapping[str, Any]) -> None:
        self.parts, self.bytes, self.file_size = (
            state["parts"],
            state["bytes"],
            state["file_size"],
        )

    def __dask_tokenize__(self) -> tuple[object, ...]:
        return (
            "oxbow.Partition",
            json.dumps(self.parts, sort_keys=True),
            self.bytes,
            self.file_size,
        )

    def _json(self) -> dict[str, Any]:
        return {"parts": self.parts, "bytes": self.bytes}
