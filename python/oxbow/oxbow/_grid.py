"""The grid: :class:`Grid`, made by :func:`grid` and :func:`disjoin`.

A grid holds its zones, the bins laid on each zone, and the shape of every
result over it. The kernel functions (:func:`oxbow.rasterize`,
:func:`oxbow.resample` and :func:`oxbow.resample_summaries`) take one as
``grid=``.
"""

from __future__ import annotations

import json
import numbers
from collections.abc import Mapping
from typing import TYPE_CHECKING, NoReturn, SupportsIndex, overload

import pyarrow as pa

from . import _core
from ._base import DataSource, _count
from ._types import Contigs, TableLike

if TYPE_CHECKING:
    from typing import Self


def _as_table(data: TableLike | DataSource) -> pa.Table:
    # An oxbow reader is read over its declared regions.
    if isinstance(data, pa.Table):
        return data
    if isinstance(data, DataSource):
        return data.read()
    # pyarrow-stubs leave out two forms that pa.table reads: an object
    # with __dataframe__, and a mapping of names to columns of any kind.
    return pa.table(data)  # pyright: ignore[reportArgumentType, reportCallIssue] -- see above


def _contigs(contigs) -> list:
    """``contigs`` as ``[name, length]`` lists: a mapping of names to
    lengths, or a sequence of ``(name, length)`` pairs, where a length is
    an int or None."""
    entries = contigs.items() if isinstance(contigs, Mapping) else contigs
    if isinstance(entries, str):
        raise TypeError(
            "contigs must be (name, length) pairs or a mapping, not a string"
        )
    try:
        it = iter(entries)
    except TypeError:
        raise TypeError(
            "contigs must be (name, length) pairs or a mapping, "
            f"not {type(contigs).__name__}"
        ) from None
    out = []
    for c in it:
        ok = isinstance(c, (tuple, list)) and len(c) == 2 and isinstance(c[0], str)
        length = c[1] if ok else None
        if ok and length is not None:
            ok = isinstance(length, numbers.Integral) and not isinstance(length, bool)
        if not ok:
            raise TypeError(
                f"contigs: {c!r} is not a (name, length) pair, where the name "
                "is a string and the length an int or None"
            )
        out.append([c[0], None if length is None else int(length)])
    return out


def _known_contigs(data: object) -> list[tuple[str, int | None]] | None:
    """The contigs of an oxbow reader whose header lists every contig it
    has, such as a BAM or bigWig file, or an indexed BED file. None for any
    other input: an in-memory table has no contig list, and a file without
    an index can have rows on a contig its header does not list."""
    if isinstance(data, DataSource) and data._core.contigs_complete():
        return data.contigs
    return None


class Grid:
    """The bins of a set of zones, and the shape of every result over them.

    A grid is made by :func:`grid` or :func:`disjoin`. It is immutable:
    each method returns a new grid with the same zones and bins. Every
    result over one grid has the same rows in the same order.

    A grid has a layout. In run form, the default, a result has one row
    per bin, with ``chrom``, ``start``, ``end`` and one column per
    statistic, in zone order and then bin order. In zone form
    (:meth:`as_zones`), a result has one row per zone, with ``chrom``,
    ``start``, ``end`` and one list column per statistic. The key columns
    ``zone_id`` (:meth:`with_zone_id`) and ``bin`` (:meth:`with_bin`) are
    added on request; together they are a full join key of a run-form
    result.

    ``Grid`` is a type, for ``isinstance`` and annotations; calling it
    raises ``TypeError``. A grid does not pickle, and two grids are equal
    only when they are the same object.

    Examples
    --------
    >>> import oxbow as ox
    >>> zones = {"chrom": ["chr1", "chr1"], "start": [0, 100], "end": [40, 140]}
    >>> g = ox.grid(zones, bins=4)
    >>> g
    Grid(bins=4, 2 zones, runs)
    >>> g.to_arrow().num_rows
    8
    >>> g.as_zones().with_zone_id()
    Grid(bins=4, 2 zones, zones, zone_id)
    """

    __slots__ = ("_core",)
    _core: _core.Grid

    def __init__(self, *args: object, **kwargs: object) -> NoReturn:
        raise TypeError("a Grid is made by ox.grid(...) or ox.disjoin(...)")

    @classmethod
    def _of(cls, core: _core.Grid) -> Self:
        g = object.__new__(cls)
        object.__setattr__(g, "_core", core)
        return g

    def __setattr__(self, name: str, value: object) -> NoReturn:
        raise AttributeError("a Grid is immutable; its methods return new grids")

    def __repr__(self) -> str:
        return repr(self._core)

    # A grid is immutable, so a copy is the grid itself.
    def __copy__(self) -> Grid:
        return self

    def __deepcopy__(self, memo: dict[int, object]) -> Grid:
        return self

    def as_runs(self) -> Grid:
        """Return the same grid in run form, one row per bin.

        Returns
        -------
        Grid
            The grid with the run layout, the default. The key columns that
            this grid has are kept.
        """
        return Grid._of(self._core.as_runs())

    def as_zones(self, coords: bool = False) -> Grid:
        """Return the same grid in zone form, one row per zone.

        Parameters
        ----------
        coords : bool, optional [default: False]
            Whether a result has ``starts`` and ``ends`` list columns that
            give each bin's coordinates. A ``bin_size`` grid then has no
            ``bin_size`` column.

        Returns
        -------
        Grid
            The grid with the zone layout. A result has ``chrom``,
            ``start``, ``end`` and one list column per statistic. A
            ``bins=n`` grid's lists are ``FixedSizeList`` of ``n``, and
            other grids' lists are ``LargeList``. A ``bin_size`` grid adds
            a constant ``bin_size`` column, and an oriented grid adds a
            ``reversed`` column. The key columns that this grid has are
            kept.
        """
        return Grid._of(self._core.as_zones(bool(coords)))

    def with_zone_id(self) -> Grid:
        """Return the same grid with a ``zone_id`` column in its results.

        Returns
        -------
        Grid
            The grid whose results start with ``zone_id``: the zone's row
            in the zone table, or the contig's position on a grid without
            zones. It is kept by :meth:`as_runs` and :meth:`as_zones`.
        """
        return Grid._of(self._core.with_zone_id())

    def with_bin(self) -> Grid:
        """Return the same grid with a ``bin`` column in its run-form results.

        Returns
        -------
        Grid
            The grid whose run-form results have a ``bin`` column, the
            bin's number within its zone, from 0, in the zone's
            orientation. It comes first, or right after ``zone_id``. Zone
            form has no ``bin`` column. It is kept by :meth:`as_runs` and
            :meth:`as_zones`.
        """
        return Grid._of(self._core.with_bin())

    def to_arrow(self) -> pa.Table:
        """Return the grid as a table, in its layout.

        The table is a result over the grid without its statistic columns:
        it has the same rows, and the same other columns in the same order.

        Returns
        -------
        pyarrow.Table
            In run form, one row per bin: ``zone_id`` and ``bin`` when the
            grid has them, then ``chrom``, ``start`` and ``end``, in zone
            order and then bin order, so a ``-`` zone's bins come in
            reverse genomic order. In zone form, one row per zone:
            ``zone_id`` when the grid has it, ``chrom``, ``start`` and
            ``end``, then ``reversed`` on an oriented grid, and ``starts``
            and ``ends`` under ``coords=True`` or a constant ``bin_size`` on
            a ``bin_size`` grid.
        """
        return pa.table(self._core.table())

    @property
    def bin_size(self) -> int:
        """The bin size: ``w`` on a ``bin_size=w`` grid, else the smallest bin width.

        Raises
        ------
        ValueError
            If the grid is a disjoin grid, or has no bins.
        """
        return self._core.bin_size()


@overload
def grid(
    zones: TableLike,
    *,
    bins: SupportsIndex | None = None,
    bin_size: SupportsIndex | None = None,
    edges: str | None = None,
    orient: str | None = None,
) -> Grid: ...


@overload
def grid(
    zones: None = None,
    *,
    contigs: Contigs,
    bins: SupportsIndex | None = None,
    bin_size: SupportsIndex | None = None,
) -> Grid: ...


def grid(
    zones: TableLike | None = None,
    *,
    contigs: Contigs | None = None,
    bins: SupportsIndex | None = None,
    bin_size: SupportsIndex | None = None,
    edges: str | None = None,
    orient: str | None = None,
) -> Grid:
    """Make a grid of bins on a table of zones, or on whole contigs.

    Give exactly one of ``bins``, ``bin_size`` and ``edges``.

    Parameters
    ----------
    zones : table-like, optional
        The zones: a table with ``chrom``, ``start`` and ``end`` columns,
        0-based and half-open, and any other columns. A zone is laid as
        given, even where it runs past its contig; a bin outside the contig
        is an empty bin. Give ``zones`` or ``contigs``, not both.
    contigs : sequence of (str, int or None), or mapping, optional
        The contigs and their lengths, such as a data source's
        ``contigs``. Each contig is one zone, from 0 to its length, so each
        length must be known.
    bins : int, optional
        The number of bins in each zone, of near-equal width.
    bin_size : int, optional
        The width of each bin, from the zone's start; the last bin of a
        zone may be shorter.
    edges : str, optional
        The name of a list column of ``zones`` that holds each zone's bin
        edges.
    orient : str, optional
        The name of the zone table's strand column. A zone on the ``-``
        strand has its bins numbered from its genomic end: in zone form its
        lists are reversed and the output has a ``reversed`` column, and in
        run form its bins come in reverse genomic order. A strand is
        ``"+"``, ``"-"``, ``"?"``, ``"."`` or null; the last three are not
        reversed.

    Returns
    -------
    Grid
        The grid, in run form and without key columns.

    Raises
    ------
    ValueError
        If not exactly one of ``bins``, ``bin_size`` and ``edges`` is
        given, or not exactly one of ``zones`` and ``contigs``. If ``bins``
        or ``bin_size`` is less than 1. If a zone is not valid, or lacks a
        column that ``edges`` or ``orient`` names; the message names the
        zone's row. If a contig's length is None. If ``edges`` or
        ``orient`` is given with ``contigs``.
    TypeError
        If ``bins`` or ``bin_size`` is not an int, or ``zones`` cannot be
        read as a table.

    Examples
    --------
    >>> import oxbow as ox
    >>> ox.grid(contigs=[("chr1", 1000), ("chr2", 500)], bin_size=100)
    Grid(bin_size=100, 2 contigs, runs)
    >>> zones = {"chrom": ["chr1"], "start": [0], "end": [10], "strand": ["-"]}
    >>> ox.grid(zones, bins=2, orient="strand").to_arrow().to_pydict()
    {'chrom': ['chr1', 'chr1'], 'start': [5, 0], 'end': [10, 5]}
    """
    cuts = [
        k
        for k, v in (("bins", bins), ("bin_size", bin_size), ("edges", edges))
        if v is not None
    ]
    if len(cuts) != 1:
        raise ValueError("give exactly one of bins, bin_size and edges")
    if zones is not None and contigs is not None:
        raise ValueError("give zones or contigs, not both")
    params: dict[str, object] = {}
    if bins is not None:
        params["bins"] = _count(bins, "bins", 1)
    if bin_size is not None:
        params["bin_size"] = _count(bin_size, "bin_size", 1)
    if edges is not None:
        params["edges"] = edges
    if orient is not None:
        params["orient"] = orient
    if contigs is not None:
        params["contigs"] = _contigs(contigs)
    table = None if zones is None else _as_table(zones)
    return Grid._of(_core.Grid.new(table, json.dumps(params)))


def disjoin(
    table: TableLike | DataSource,
    zones: TableLike | None = None,
    *,
    contigs: Contigs | None = None,
    orient: str | None = None,
) -> Grid:
    """Make a grid whose bins are cut at the starts and ends of a table's rows.

    Each zone is cut at the starts and ends of the rows of ``table`` inside
    it, so the set of rows that overlap a bin is the same over the whole
    bin.

    Parameters
    ----------
    table : table-like
        The defining table, with ``chrom``, ``start`` and ``end`` columns,
        0-based and half-open, such as the members to rasterize. An oxbow
        reader is read whole.
    zones : table-like, optional
        The zones to cut. Without zones, each contig is a zone from 0 to
        its length in ``contigs``, or else to the last end of ``table``'s
        rows on it.
    contigs : sequence of (str, int or None), or mapping, optional
        The contigs and their lengths. Without zones, they are the zones,
        and rows of ``table`` on other contigs are left out. With zones,
        rows are cut at a contig's known length, and each zone's contig must
        be listed. By default, a reader's contigs are used when its header
        lists every contig it has, as a BAM or bigWig file does. Otherwise,
        the contigs are those of ``table``'s rows, in the order they first
        appear.
    orient : str, optional
        The name of the zone table's strand column, as for :func:`grid`.

    Returns
    -------
    Grid
        The grid, in run form and without key columns.

    Raises
    ------
    ValueError
        If a zone is not valid, or lies on a contig not in ``contigs`` or
        in the reader's header; a reader is checked before it is read. If
        ``table`` lacks ``chrom``, ``start`` or ``end``.
    TypeError
        If ``table`` or ``zones`` cannot be read as a table.

    Examples
    --------
    >>> import oxbow as ox
    >>> reads = {"chrom": ["chr1", "chr1"], "start": [0, 5], "end": [10, 20]}
    >>> ox.disjoin(reads).to_arrow().to_pydict()
    {'chrom': ['chr1', 'chr1', 'chr1'], 'start': [0, 5, 10], 'end': [5, 10, 20]}
    """
    if contigs is None:
        known = _known_contigs(table)
    else:
        known = [(c, n) for c, n in _contigs(contigs)]
    zone_table = None if zones is None else _as_table(zones)
    if zone_table is not None and contigs is None and known is not None:
        # The one contig check, against the reader's header, before the
        # reader is read.
        _core.Grid.new(zone_table, json.dumps({"bin_size": 1})).check_contigs(known)
    return Grid._of(_core.Grid.disjoin(_as_table(table), zone_table, known, orient))
