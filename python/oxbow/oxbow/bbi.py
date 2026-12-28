"""bigWig and bigBed data sources, and their zoom levels."""

from __future__ import annotations

import math
from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
    NoReturn,
    SupportsFloat,
    SupportsIndex,
    TypedDict,
    cast,
)

import pyarrow as pa

from . import io as _io
from ._base import DataSource, FieldDecl, _index
from .io import SourceLike

if TYPE_CHECKING:
    from ._core import BbiTable


def _real(value: object, name: str) -> float:
    """``value`` as a float. A value that is not a number, or is a bool,
    raises TypeError. An int too large for a float is infinite, with its
    sign."""
    if isinstance(value, (bool, str, bytes)):
        raise TypeError(f"{name} must be a number, not {type(value).__name__}")
    try:
        return float(value)  # pyright: ignore[reportArgumentType] -- checked at run time
    except OverflowError:
        return math.inf if value > 0 else -math.inf  # pyright: ignore[reportOperatorIssue] -- an int
    except (TypeError, ValueError):
        raise TypeError(
            f"{name} must be a number, not {type(value).__name__}"
        ) from None


class _Bbi(DataSource):
    """What the bigWig and bigBed data sources share: the header, the zoom
    levels, and the choice of a zoom level for a bin size."""

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: BbiTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    _kind = ""
    _format = "bbi"

    def __init__(
        self,
        source: SourceLike,
        *,
        bed_schema: str | None = None,
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ) -> None:
        super().__init__(_io.as_source(source), batch_size)
        self._options = {"schema": bed_schema, "coords": coords}
        self._zoom_counts: list[int] | None = None
        # The header, and any header structure a writer put past the data
        # (pybigtools writes the chromosome tree there), read by the
        # opening in two rounds.
        self._open()
        if self._kind and self._file.kind() != self._kind:
            raise ValueError(
                f"{self._source.describe()} is a {self._file.kind()}; use {'BigBedFile' if self._file.kind() == 'bigbed' else 'BigWigFile'}"
            )

    def _make(self) -> None:
        self._file = self._opened.bbi_file()
        super()._make()

    @property
    def kind(self) -> Literal["bigwig", "bigbed"]:
        """``"bigwig"`` or ``"bigbed"``."""
        return self._file.kind()

    def _header_metadata(self) -> dict[str, Any]:
        """The header's fields. It includes ``zoom_levels``, with each
        level's ``reduction`` and ``record_count``, ``total_summary`` (None
        when the file has none) and ``auto_sql`` (None for a bigWig, and
        for a bigBed that has none). The zoom levels' record counts are
        read on first use, in one request of four bytes per level."""
        if self._zoom_counts is None:
            opening = self._opened.zoom_counts()
            _io._drive(opening, self._source)
            # The zoom-counts opening gives integers.
            self._zoom_counts = cast("list[int]", opening.result())
        h = self._file.header()
        for z, count in zip(h["zoom_levels"], self._zoom_counts):
            z["record_count"] = count
        return h

    @property
    def auto_sql(self) -> str | None:
        """The autoSql declaration of the records, as the file holds it.

        It is None for a bigWig, and for a bigBed that has none.
        """
        return self._file.header()["auto_sql"]

    @property
    def zoom_levels(self) -> list[int]:
        """The resolution of each zoom level, in bases, in file order.

        A level's resolution is the number of bases that each of its summary
        records covers. :meth:`zoom` gives the records of a level, and
        ``metadata()`` the number of them.
        """
        return self._file.zoom_levels()

    def level_for(
        self,
        bin_size: SupportsFloat | SupportsIndex,
        *,
        min_records_per_bin: SupportsFloat | SupportsIndex = 2,
    ) -> int | None:
        """Choose the zoom level for summaries in bins of ``bin_size`` bases.

        Parameters
        ----------
        bin_size : float
            The size of the bins, in bases. It need not be whole. For an
            ``ox.grid(zones, bins=n)`` grid, pass ``g.bin_size``, the
            smallest bin width, or a zone's width divided by ``n``.
        min_records_per_bin : float, optional [default: 2]
            The number of the level's reductions that a bin must span, at
            least. See Notes.

        Returns
        -------
        int or None
            The coarsest level whose reduction is at most
            ``bin_size / min_records_per_bin``. None when no level is that
            fine, and when ``bin_size`` is not a positive finite number.

        Raises
        ------
        TypeError
            If ``bin_size`` or ``min_records_per_bin`` is not a number, or is
            a bool.
        ValueError
            If ``min_records_per_bin`` is not a positive finite number.

        Notes
        -----
        JS chooses its zoom levels by the same rule. The count of records
        per bin is a minimum, and nominal. Reductions are usually 4 apart,
        so with the default a bin spans from 2 to about 8 records. A
        record can be shorter than its reduction at a gap in the data or a
        contig's end, and a bin with no data holds none. With 1, a bin can
        hold a single record, and about a quarter as many records are read
        as with the default.

        A level's records start where the file's data starts, not on a
        grid from 0, so they need not lie inside the bins.
        :func:`oxbow.resample_summaries` splits a record that crosses a
        bin's edge by default::

            bw = ox.BigWigFile("x.bw")
            g = ox.grid(zones, bin_size=1000)
            level = bw.level_for(g.bin_size)
            if level is None:
                t = ox.resample(bw.with_regions(view).read(), grid=g,
                                signal="value", statistics="mean")
            else:
                summ = bw.zoom(level).with_regions(view).read()
                t = ox.resample_summaries(summ, grid=g, statistics="mean")

        Here ``view`` is the regions to read and ``zones`` the zones of the
        bins.
        """
        size = _real(bin_size, "bin_size")
        per_bin = _real(min_records_per_bin, "min_records_per_bin")
        if not (math.isfinite(per_bin) and per_bin > 0):
            raise ValueError(
                f"min_records_per_bin must be a positive finite number, not {min_records_per_bin!r}"
            )
        if not (math.isfinite(size) and size > 0):
            return None
        return self._file.level_for(size, per_bin)

    def zoom(self, level: SupportsIndex) -> BbiZoom:
        """The summary records of one zoom level.

        Parameters
        ----------
        level : int
            The level's position in :attr:`zoom_levels`. A negative level
            counts from the end.

        Returns
        -------
        BbiZoom
            A data source over the level's records. It keeps the regions
            declared on this reader, since they name the same places, and
            no partitioning.

        Raises
        ------
        ValueError
            If this reader is one partition of a file.
        IndexError
            If the file has no such level.
        TypeError
            If ``level`` is not an int, or is a bool.
        """
        self._check_not_partition("zoom")
        levels = len(self._file.zoom_levels())
        k = _index(level, "level")
        if k < 0:
            k += levels
        if not 0 <= k < levels:
            raise IndexError(
                f"no zoom level {level}: the file has {levels} (0 to {levels - 1})"
            )
        # The file's state, with the level as its only option: nothing is
        # fetched or parsed again. BbiZoom's constructor is not public.
        zoom = self._declare(
            BbiZoom, _options={"zoom": k}, _partitioning=None, _partition=None
        )
        zoom._make()
        return zoom


class BigWigFile(_Bbi):
    """A bigWig file data source.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.
    batch_size : int, optional [default: 4096]
        The number of rows in each Arrow record batch when a read does not
        give one. It cannot be changed later.

    Notes
    -----
    A bigWig file has its own index, so range queries and partitioning are
    always supported. Each row is an interval with one ``value``. The zoom
    levels hold precomputed summaries; see :meth:`zoom` and
    :meth:`level_for`. :func:`oxbow.slice` gives the values base by base,
    for many regions at once.

    :meth:`metadata` gives the file's header under ``"header"``, with
    the keys ``kind``, ``version``, ``field_count``,
    ``defined_field_count``, ``uncompress_buf_size``,
    ``full_data_offset``, ``full_index_offset``, ``zoom_levels``,
    ``total_summary``, ``auto_sql`` and ``chrom_count``. There is no
    ``"index"`` entry.
    """

    _kind = "bigwig"

    def __init__(
        self,
        source: SourceLike,
        *,
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ) -> None:
        super().__init__(source, coords=coords, batch_size=batch_size)


class BigBedFile(_Bbi):
    """A bigBed file data source.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.
    bed_schema : str, optional [default: "autosql"]
        How the fields of the records are typed. ``"autosql"`` uses the
        file's own autoSql declaration. A BED schema specifier, such as
        ``"bed6"`` or ``"bed3+"``, types the records as for :class:`BedFile`.
        It is not named ``schema``, since :attr:`schema` is the Arrow schema
        of the output.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.
    batch_size : int, optional [default: 4096]
        The number of rows in each Arrow record batch when a read does not
        give one. It cannot be changed later.

    Notes
    -----
    A bigBed file has its own index, so range queries and partitioning are
    always supported. The zoom levels hold precomputed summaries of
    coverage; see :meth:`zoom` and :meth:`level_for`.

    :meth:`metadata` gives the file's header under ``"header"``, with
    the keys ``kind``, ``version``, ``field_count``,
    ``defined_field_count``, ``uncompress_buf_size``,
    ``full_data_offset``, ``full_index_offset``, ``zoom_levels``,
    ``total_summary``, ``auto_sql`` and ``chrom_count``. There is no
    ``"index"`` entry.
    """

    _kind = "bigbed"

    def __init__(
        self,
        source: SourceLike,
        *,
        bed_schema: str = "autosql",
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ) -> None:
        super().__init__(
            source, bed_schema=bed_schema, coords=coords, batch_size=batch_size
        )

    @property
    def bed_schema(self) -> str:
        """How this file's records are typed.

        It is ``"autosql"`` or the BED schema specifier the file was opened
        with.
        """
        return self._options["schema"]

    @property
    def fields(self) -> list[FieldDecl]:
        """The columns that the file's autoSql declares past the standard BED columns.

        They are in schema order, as :attr:`BedFile.fields` gives them.

        Each entry is a dict ``{"name": ..., "type": ..., "list": ...}``,
        with the exact type word that :class:`BedFile` accepts, such as
        ``"u32"``. It is ``[]`` unless ``bed_schema`` is ``"autosql"``: a
        specifier such as ``"bed12+3"`` sets the whole layout. The fields
        cannot be declared: the layout is set by ``bed_schema`` alone.
        """
        if self.bed_schema != "autosql":
            return []
        return [
            {"name": f.name, **_field_type(f.type)}
            for f in self.schema
            if f.name not in _BED_COLUMNS
        ]


# The standard BED columns, and the column that holds the rest of a line.
_BED_COLUMNS = {
    "chrom",
    "start",
    "end",
    "name",
    "score",
    "strand",
    "thick_start",
    "thick_end",
    "item_rgb",
    "block_sizes",
    "block_starts",
    "rest",
}

_TYPE_WORDS = {
    pa.int8(): "i8",
    pa.int16(): "i16",
    pa.int32(): "i32",
    pa.int64(): "i64",
    pa.uint8(): "u8",
    pa.uint16(): "u16",
    pa.uint32(): "u32",
    pa.uint64(): "u64",
    pa.float32(): "f32",
    pa.float64(): "f64",
    pa.string(): "string",
    pa.large_string(): "lstring",
}


class _TypeWord(TypedDict):
    type: str
    list: bool


def _field_type(t: pa.DataType) -> _TypeWord:
    """The exact type word of a bigBed column, as ``{"type": ..., "list":
    ...}``, in the form :class:`BedFile` accepts. An autoSql ``enum`` (a
    dictionary) gives ``"string"``, and a ``set`` is a list of them. A
    fixed-size list of ``n`` gives the word with ``[n]``."""
    if pa.types.is_fixed_size_list(t):
        return {
            "type": f"{_field_type(t.value_type)['type']}[{t.list_size}]",
            "list": False,
        }
    if pa.types.is_list(t) or pa.types.is_large_list(t):
        return {"type": _field_type(t.value_type)["type"], "list": True}
    if pa.types.is_dictionary(t):
        return {"type": "string", "list": False}
    return {"type": _TYPE_WORDS[t], "list": False}


class BbiZoom(_Bbi):
    """One zoom level of a bigWig or bigBed file, as a data source.

    Made by :meth:`BigWigFile.zoom` or :meth:`BigBedFile.zoom`; the class
    is exported for annotations, and its constructor is not public. Each
    row is a summary of the values in an interval: ``bases_covered``,
    ``nan_count``, ``min``, ``max``, ``sum`` and ``sum_squares``. Its
    schema is fixed, so the file's ``bed_schema`` and ``coords`` do not
    apply. It shares the file's opening, has the file's header and zoom
    levels, and keeps the file's declared regions and no partitioning.

    Notes
    -----
    :meth:`metadata` gives the header of the level's file under
    ``"header"``, with the keys ``kind``, ``version``, ``field_count``,
    ``defined_field_count``, ``uncompress_buf_size``,
    ``full_data_offset``, ``full_index_offset``, ``zoom_levels``,
    ``total_summary``, ``auto_sql`` and ``chrom_count``. There is no
    ``"index"`` entry.
    """

    def __init__(self, *args: object, **kwargs: object) -> NoReturn:
        raise TypeError("a BbiZoom is made by BigWigFile.zoom(k) or BigBedFile.zoom(k)")

    @property
    def level(self) -> int:
        """The level's position in the file's ``zoom_levels``."""
        return self._options["zoom"]

    def __repr__(self) -> str:
        return f"BbiZoom({self._source.describe()!r}, level={self.level})"
