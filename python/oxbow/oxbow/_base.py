"""The base class of every data source, :class:`DataSource`: declaring
regions and partitions, reading, and conversion to pandas, Polars, Dask,
DuckDB and DataFusion."""

from __future__ import annotations

import json
import numbers
import os
import sys
import warnings
from collections.abc import Callable, Iterable, Mapping
from typing import (
    TYPE_CHECKING,
    Any,
    ClassVar,
    Literal,
    Never,
    Protocol,
    Self,
    SupportsIndex,
    TypeAlias,
    TypeVar,
    cast,
    overload,
)

import pyarrow as pa

from . import io as _io
from ._regions import (
    Partition,
    Region,
    RegionDecl,
    Unplaced,
    union,
)

# Exclude and FieldDecl were defined here, and stay importable from here.
from ._types import Exclude, FieldDecl, NameArray  # noqa: F401 -- Exclude is kept as oxbow._base.Exclude

if TYPE_CHECKING:
    import dask.dataframe as dd
    import duckdb
    import pandas as pd
    import polars as pl

    from . import _core
    from ._core import _AnyTable, _Scannable

    _T = TypeVar("_T")


# The types below are named in public signatures. They are defined at
# runtime, not under TYPE_CHECKING, so that only the optional libraries'
# types are missing when typing.get_type_hints reads a signature (see
# docs/python-api.md).


# A DataFusion SessionContext, as to_datafusion uses it. datafusion is
# not a dependency, so its classes are described by what is called.
class _SessionContext(Protocol):
    def register_table(self, name: str, table: _TableProvider, /) -> object: ...


# What oxbow_datafusion.open_table returns: a DataFusion table provider.
class _TableProvider(Protocol):
    def __datafusion_table_provider__(self) -> object: ...


# A credential function: Polars' credential providers, or any function
# that returns (settings, expiry in seconds since the epoch or None).
_Credentials: TypeAlias = Callable[[], tuple[Mapping[str, str], float | None]]


def _count(value, name: str, least: int) -> int:
    """``value`` as an int of at least ``least``. A value that is not an
    integer raises TypeError, and one below ``least`` raises ValueError."""
    if isinstance(value, bool) or not isinstance(value, numbers.Integral):
        raise TypeError(f"{name} must be an int, not {type(value).__name__}")
    if value < least:
        raise ValueError(f"{name} must be at least {least}, not {value}")
    return int(value)


def _index(value, name: str) -> int:
    """``value`` as an int index. A value that is not an integer, or is a
    bool, raises TypeError."""
    if isinstance(value, bool) or not isinstance(value, numbers.Integral):
        raise TypeError(f"{name} must be an int, not {type(value).__name__}")
    return int(value)


class Discover:
    """A request to discover a declaration by reading records.

    It is made by :func:`discover`. A constructor or a ``with_*`` method
    given one reads the file to find the keys its records carry, and
    declares them.

    Parameters
    ----------
    scan_rows : int, optional [default: 1024]
        The number of records to read, or ``-1`` for the whole file.

    Raises
    ------
    TypeError
        If ``scan_rows`` is not an int, or is a bool.
    ValueError
        If ``scan_rows`` is less than -1.
    """

    __slots__ = ("scan_rows",)

    scan_rows: int
    """The number of records to read, or ``-1`` for the whole file."""

    def __init__(self, scan_rows: SupportsIndex = 1024) -> None:
        scan_rows = _index(scan_rows, "scan_rows")
        if scan_rows < -1:
            raise ValueError(
                f"scan_rows is a number of records, or -1 for the whole file, not {scan_rows}"
            )
        self.scan_rows = scan_rows

    def __repr__(self) -> str:
        return f"discover({self.scan_rows})"

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Discover) and other.scan_rows == self.scan_rows

    def __hash__(self) -> int:
        return hash(("discover", self.scan_rows))


def discover(scan_rows: SupportsIndex = 1024) -> Discover:
    """Discover a declaration by reading records.

    Pass it in place of a declaration of SAM, BAM or CRAM tags, GFF or GTF
    attributes, or VCF or BCF INFO keys. A constructor takes it, as in
    ``BamFile(path, tags=ox.discover(100))``, and so does the builder, as
    in :meth:`BamFile.with_tags`. The records are read when the reader is
    made. For INFO keys, the declaration is the keys the header declares
    and the keys found.

    Parameters
    ----------
    scan_rows : int, optional [default: 1024]
        The number of records to read. ``-1`` reads the whole file, which
        can be slow for a large one. With an index, the first records are those of each contig in the
        order of ``contigs``, then the unplaced records of a BAM or CRAM
        file. Without an index, they are the first records of the file.

    Returns
    -------
    Discover
        The request, to pass in place of the declaration.

    Raises
    ------
    TypeError
        If ``scan_rows`` is not an int, or is a bool.
    ValueError
        If ``scan_rows`` is less than -1.

    Examples
    --------
    ::

        bam.with_tags()                            # the same as ox.discover(1024)
        bam.with_tags(ox.discover(-1))             # read the whole file
        ox.BamFile(path, tags=ox.discover(100))    # in the constructor
    """
    return Discover(scan_rows)


# For each selection argument (docs/python-api.md section 2): what ``True``
# stands for, and, where ``ox.discover(n)`` is taken, the declaration in
# force while the records are read. A base of None: discovery is not taken.
# ``undeclared`` is the catch-all argument of every builder.
_SELECTIONS: dict[str, tuple[object, object]] = {
    "tags": (Discover(1024), False),
    "attributes": (Discover(1024), False),
    "info_fields": ("*", "*"),
    "samples": ("*", None),
    "genotype_fields": ("*", None),
    "undeclared": ("*", None),
}


# The key selections whose keys no header declares, so that "*" and an
# exclusion select nothing: the argument, what its keys are called, and its
# builder.
_HEADERLESS = {
    "tags": ("SAM tags", "with_tags"),
    "attributes": ("GFF and GTF attributes", "with_attributes"),
}


def _headerless(arg: str, value: _T) -> _T:
    """``value``, unless ``arg`` is a selection whose keys no header
    declares, where ``"*"`` and an exclusion raise ValueError."""
    if arg in _HEADERLESS:
        what, builder = _HEADERLESS[arg]
        raise ValueError(
            f"{arg}={value!r} selects the keys that a header declares, and "
            f"{what} have none: list them, pass ox.discover(n), or use "
            f"{builder}(False, undeclared=True) for the {arg}_other column"
        )
    return value


def _selection(
    arg: str, value: object
) -> bool | str | dict[str, list[str]] | Discover | list[object]:
    """A selection as the core reads it: ``False`` (the column is left
    out), ``"*"``, a list of entries, ``{"exclude": [...]}``, or a
    :class:`Discover` for ``_make`` to resolve. ``arg`` is the Python
    argument name, which the error messages give.

    ``True`` is replaced by the argument's automatic choice. ``None``, a
    string other than ``"*"`` and any value not in the contract's table
    raise ``TypeError``. Each entry of a list goes through :func:`_field`.
    """
    auto, base = _SELECTIONS[arg]
    if value is True:
        value = auto
    if value is False:
        return False
    takes = (
        'True, False, "*", a list, {"exclude": [...]} or ox.discover(n)'
        if base is not None
        else 'True, False, "*", a list or {"exclude": [...]}'
    )
    if isinstance(value, Discover):
        if base is None:
            raise TypeError(
                f"{arg} does not take ox.discover(n). Only tags, attributes "
                "and info_fields are discovered."
            )
        return value
    if value is None:
        if arg == "undeclared":
            raise TypeError(
                "undeclared=None is not a selection. Write False to leave the "
                "catch-all column out, or True to gather every undeclared key."
            )
        raise TypeError(
            f"{arg}=None is not a selection. Write False to leave the column "
            "out, or [] for a column with no keys."
        )
    # Compare with "*" only once the value is known to be a string: a
    # pandas Series compared with a string gives a Series.
    if isinstance(value, str):
        if value == "*":
            return _headerless(arg, "*")
        raise TypeError(
            f"{arg}={value!r} is not a selection. Write [{value!r}] for one "
            "name, or False to leave the column out."
        )
    if isinstance(value, bytes):
        raise TypeError(f"{arg}={value!r} is not a selection. A selection is {takes}.")
    # A dict is iterable, so it is checked before the general case.
    if isinstance(value, dict):
        if set(value) != {"exclude"}:
            raise TypeError(
                f'{arg}={value!r} is not a selection. A dict is {{"exclude": [...]}}.'
            )
        ex = value["exclude"]
        if isinstance(ex, (str, bytes)):
            raise TypeError(
                f'{arg}={value!r} is not a selection. Write {{"exclude": [{ex!r}]}}.'
            )
        try:
            names = list(ex)
        except TypeError:
            raise TypeError(
                f'{arg}={value!r} is not a selection. A dict is {{"exclude": [...]}}.'
            ) from None
        for name in names:
            if not isinstance(name, str):
                raise TypeError(
                    f"{arg}={value!r} is not a selection. Each excluded name "
                    f"is a string, not {name!r}."
                )
        return _headerless(arg, {"exclude": names})
    try:
        # Not iterable: list() raises TypeError, caught here.
        entries = list(cast("Iterable[object]", value))
    except TypeError:
        raise TypeError(
            f"{arg}={value!r} is not a selection. A selection is {takes}."
        ) from None
    return [_field(e) for e in entries]


def _entries(arg: str, value: object, *, gaps: bool = False) -> list[object]:
    """A list of declarations as the core reads it, each through
    :func:`_field`. With ``gaps``, an entry may be ``None``, for a column
    that is left out. A string, ``None``, a dict or a value that is not
    iterable raises ``TypeError``."""
    if value is None or isinstance(value, (str, bytes, dict)):
        raise TypeError(f"{arg}={value!r} is not a list of declarations.")
    try:
        # Not iterable: list() raises TypeError, caught here.
        entries = list(cast("Iterable[object]", value))
    except TypeError:
        raise TypeError(f"{arg}={value!r} is not a list of declarations.") from None
    return [None if gaps and e is None else _field(e) for e in entries]


def _common(field: pa.Field) -> FieldDecl:
    """The declaration of one field of a keyed column in the common form,
    ``{"name": ..., "type": ..., "list": ...}``, read from its Arrow type.
    A builder given it makes a field of the same type."""
    t = field.type
    is_list = pa.types.is_list(t) or pa.types.is_large_list(t)
    if is_list:
        # is_list or is_large_list said which type it is.
        t = cast("pa.ListType | pa.LargeListType", t).value_type
    if pa.types.is_string(t) or pa.types.is_large_string(t):
        name = "string"
    elif pa.types.is_boolean(t):
        name = "bool"
    elif pa.types.is_integer(t):
        name = "int"
    elif pa.types.is_floating(t):
        name = "float"
    elif pa.types.is_binary(t) or pa.types.is_large_binary(t):
        name = "bytes"
    else:
        raise TypeError(f"{field.name} has no common type: {field.type}")
    return {"name": field.name, "type": name, "list": is_list}


def _outside_package() -> int:
    """The ``stacklevel`` of the first frame outside the ``oxbow`` package,
    counted from the caller of this function, so that a warning points at
    the user's line whatever path inside the package reached it."""
    here = os.path.dirname(os.path.abspath(__file__))
    frame = sys._getframe(1)
    level = 1
    while frame is not None:
        if not os.path.abspath(frame.f_code.co_filename).startswith(here + os.sep):
            return level
        frame = frame.f_back
        level += 1
    return level


_TYPE_NAMES = {str: "string", int: "int", float: "float", bool: "bool", bytes: "bytes"}


def _field(spec: object) -> object:
    """A declaration as the core reads it: the common form
    ``{"name": ..., "type": ..., "list": ...}`` with a builtin type (``int``)
    spelled as its name (``"int"``); any other declaration unchanged."""
    if isinstance(spec, dict) and "type" in spec:
        out = dict(spec)
        out["type"] = _TYPE_NAMES.get(out["type"], out["type"])
        return out
    return list(spec) if isinstance(spec, tuple) else spec


def _query_of(r):
    """The core's query for a declaration: None for every record, and
    ``{"union": ...}`` for a region."""
    if r is None:
        return None
    return {"union": [list(i) for i in r._intervals]}


def _declared(regions):
    """A declaration of regions as :meth:`DataSource.with_regions` keeps it:
    None, :class:`Unplaced`, or a :class:`Region`, the union of the
    intervals given in any form that :func:`union` accepts."""
    if regions is None or isinstance(regions, Unplaced):
        return regions
    return union(regions)


def _column_list(columns) -> list[str]:
    """``columns`` as a list of names. A bare string or bytes, a value that
    is not iterable, or an entry that is not a string raises TypeError."""
    if isinstance(columns, (str, bytes)):
        raise TypeError(
            f"columns={columns!r} is not a list of columns. "
            f"Write [{columns!r}] for one column."
        )
    try:
        names = list(columns)
    except TypeError:
        raise TypeError(
            f"columns must be a list of column names, not {type(columns).__name__}"
        ) from None
    for i, name in enumerate(names):
        if not isinstance(name, str):
            raise TypeError(
                f"columns[{i}] must be a column name (str), not {type(name).__name__}"
            )
    return names


def _reader(scan) -> pa.RecordBatchReader:
    """A core scan as a pyarrow reader. pyarrow iterates the scan in
    Python, so an exception from the source or the scan keeps its type."""
    return pa.RecordBatchReader.from_batches(
        pa.schema(scan.schema), map(pa.record_batch, scan)
    )


def _no_region(args: tuple, method: str) -> None:
    """Raise for a region given to ``read`` or ``scan``, which read the
    declaration instead."""
    if args:
        shown = ", ".join(repr(a) for a in args)
        raise TypeError(
            f"{method}() takes no region; declare it with "
            f"with_regions(...).{method}(), as in with_regions({shown}).{method}()"
            if len(args) == 1
            else f"{method}() takes no region; declare it with "
            f"with_regions(...).{method}(), as in with_regions(({shown})).{method}()"
        )


@overload
def _source_url(source: _io.Source, what: str, engine: str) -> str: ...


@overload
def _source_url(source: _io.Source | None, what: str, engine: str) -> str | None: ...


def _source_url(source: _io.Source | None, what: str, engine: str) -> str | None:
    """The path or URL of ``source``, for ``engine`` to open itself. None
    when there is no source, as for a companion that was not found.

    Raises
    ------
    ValueError
        If the source has no path or URL, as for a source made from bytes
        or a file object.
    """
    if source is None:
        return None
    url = source.url()
    if url is None:
        raise ValueError(
            f"the {what} ({source.describe()}) has no path or URL for {engine} to read; "
            "open it from a path or URL"
        )
    return url


class DataSource:
    """The base class of every data source.

    A data source is one file, read as its declarations say. It is made by
    a format's class, such as :class:`BamFile`, and is not made directly.
    It declares what it reads: the format's options (columns, fields,
    samples, coordinates), the regions (:meth:`with_regions`) and how a
    read is split (:meth:`with_partitions`). It reads nothing until asked:
    :meth:`read`, :meth:`scan`, :meth:`partition`, or a conversion such as
    :meth:`to_polars` reads what it declares. Use this class for type hints
    and ``isinstance`` checks.

    Notes
    -----
    Every reader is a data source, so ``isinstance(x, DataSource)`` is
    True for a reader of any format, for a :class:`BbiZoom`, and for a
    partition of a reader.

    Each format's class states what that format cannot do. A
    :class:`CramFile` makes no partitions, so :meth:`with_partitions` and
    :meth:`partition` raise ``NotImplementedError`` on it, and
    :meth:`to_polars` and :meth:`to_dask` read it in one piece. A
    :class:`FastaFile` and a :class:`FastqFile` read no regions, so
    :meth:`with_regions` raises ``ValueError`` on them.
    """

    # The subclass contract, for maintainers:
    #
    # - A subclass sets ``_format``, the format's name in the core's
    #   registry. The core opens the file by it, makes its table, and
    #   reports what its records allow (``_capabilities``): whether they
    #   have a locus, so that regions can be declared, and whether some have
    #   no position, as an alignment file's unplaced reads. The engines read
    #   the format by the same name.
    # - A subclass that cannot do something the base class does says so in
    #   its own code: CRAM sets ``_no_partitions``, the reason it makes no
    #   partitions, so that ``with_partitions`` and ``partition`` raise with
    #   it and ``to_polars`` and ``to_dask`` read the whole declaration in
    #   one piece.
    # - ``_open`` opens the file through the core's open protocol.
    #   ``_core`` is then the extension's table object, and ``_index`` is
    #   the source the index was read from.

    if TYPE_CHECKING:
        # Set by _make from Opened.table; a subclass narrows it to its
        # format's classes. Every subclass sets _format.
        _core: _AnyTable
        _format: ClassVar[str]
        # The JSON options that the core reads, by format.
        _options: dict[str, Any]
        _opened: _core.Opened
        _snapshot: bytes
        _companions: dict[str, _io.Source | None]
    else:
        _core = None
        _format: str | None = None
    _no_partitions: str | None = None
    _index: _io.Source | None = None

    def __init__(self, source: _io.Source, batch_size: SupportsIndex):
        self._source = source
        self._batch_size = _count(batch_size, "batch_size", 1)

    @property
    def batch_size(self) -> int:
        """The number of rows in each batch when a read does not give one.

        It cannot be changed on a reader. To read with another size, pass
        ``batch_size=`` to :meth:`scan`, :meth:`read` or a conversion.
        """
        return self._batch_size

    def _open(self, named: dict[str, object] | None = None) -> None:
        """Open the file, with its companions as ``named`` gives them (see
        ``io._open``), and make the table from ``_options``. The
        opening's snapshot is kept, so that a pickled data source opens
        again from it without I/O."""
        self._opened, found, self._snapshot = _io._open(
            self._format, self._source, named
        )
        self._companions = found
        self._index = found.get("index") or found.get("fai")
        self._make()

    def _make(self) -> None:
        """Make the core's table from ``_options``. A selection that asks
        for discovery (a :class:`Discover`) is resolved first: the records
        are read under the base declaration (no tags or attributes, or the
        header's INFO keys), and the keys found are declared with it. The
        resolved list is kept in ``_options``, so a copy or a pickle does
        not discover again."""
        for key, (_, base) in _SELECTIONS.items():
            wanted = self._options.get(key)
            if isinstance(wanted, Discover):
                self._options = {**self._options, key: base}
                self._core = self._opened.table(json.dumps(self._options))
                keys = (getattr(self, key) or []) + self._discover(wanted.scan_rows)
                self._options = {**self._options, key: _selection(key, keys)}
        self._core = self._opened.table(json.dumps(self._options))

    def _keys_of(self, option: str, column: str) -> list[FieldDecl] | Literal[False]:
        """A keyed column's declaration in the common form, read from the
        schema, or ``False`` when the column is left out."""
        if self._options[option] is False:
            return False
        # A keyed column is a struct, whose fields are its keys.
        struct = cast("pa.StructType", self.schema.field(column).type)
        return [_common(f) for f in struct]

    def _with_options(self, **changes: object) -> Self:
        """The same opened file under another declaration: nothing is
        fetched or parsed again."""
        new = self._declare(_options={**self._options, **changes})
        new._make()
        return new

    # The parsed header is free-form, by format, so its values are Any.
    def metadata(self) -> dict[str, Any]:
        """The file's metadata, by where the file keeps it.

        Returns
        -------
        dict
            Up to two keys, each present only when the file keeps metadata
            there:

            * ``"header"``: the file's own header, parsed into a dict. Its
              keys are the format's, as each class documents.
            * ``"index"``: what the index records about the file: the
              fields of its tabix header, where it has one, and the number
              of unplaced records, where the index counts them and the
              reader has no ``unplaced`` property. A FASTA index gives its
              ``.fai`` rows.

            A format with neither, such as FASTQ, gives ``{}``.

        Notes
        -----
        The ``header`` property, on the formats that have a text header,
        is the same header as the file holds it.
        """
        out: dict[str, Any] = {}
        header = self._header_metadata()
        if header is not None:
            out["header"] = header
        index = self._index_metadata()
        if index is not None:
            out["index"] = index
        return out

    def _header_metadata(self) -> dict[str, Any] | None:
        """The parsed header, for :meth:`metadata`; None when there is none."""
        return None

    def _index_metadata(self) -> dict[str, Any] | None:
        """What the index records, for :meth:`metadata`; None when there is
        none."""
        return self._core.index_metadata()

    def _facts(self) -> dict[str, Any]:
        """What opening the file learned, as the core reports it: the
        ``format``, the ``contigs``, the ``encoding`` where it matters, and
        the status of each companion file. Private: the API has no
        companion status."""
        return self._opened.info()

    @property
    def has_index(self) -> bool:
        """Whether an index is in use.

        It is always True for bigWig, bigBed and :class:`BbiZoom`, whose
        index is inside the file, and always False for FASTQ. See
        :meth:`with_regions` for what a read without an index does.
        """
        return self._core.has_index()

    @property
    def schema(self) -> pa.Schema:
        """The Arrow schema of every declared column.

        A scan with ``columns`` returns those columns of it, in that order.
        """
        return pa.schema(self._core.schema())

    @property
    def columns(self) -> list[str]:
        """Every declared column."""
        return self.schema.names

    @property
    def contigs(self) -> list[tuple[str, int | None]]:
        """The contigs, as ``(name, length)`` pairs in the file's order.

        The length is None when the file does not state it.
        """
        return self._core.contigs()

    @property
    def source(self) -> _io.Source:
        """The adapter from :mod:`oxbow.io` that the file is read through."""
        return self._source

    def _scan_options(
        self,
        batch_size: SupportsIndex | None,
        columns: Iterable[str] | None = None,
        limit: SupportsIndex | None = None,
    ) -> str:
        self._check_size()
        s = self._source
        return json.dumps(
            {
                "columns": None if columns is None else _column_list(columns),
                "batch_size": self.batch_size
                if batch_size is None
                else _count(batch_size, "batch_size", 1),
                "group": s.group,
                "block_size": s.block_size,
                "merge_gap": s.merge_gap,
                "window": s.window,
                "file_size": s.size,
                "limit": None if limit is None else _count(limit, "limit", 0),
            }
        )

    def _scan_query(
        self,
        query: object,
        columns: Iterable[str] | None,
        batch_size: SupportsIndex | None,
        limit: SupportsIndex | None,
    ) -> pa.RecordBatchReader:
        """The scan of the core's query (``oxbow::plan::Query`` as JSON)."""
        # CramFile overrides scan and makes no partitions, so a CramTable
        # never reaches here.
        table = cast("_Scannable", self._core)
        reader = table.scan(
            json.dumps(query),
            self._source.read_ranges,
            self._scan_options(batch_size, columns, limit),
        )
        return _reader(reader)

    # The declarations of what a read covers and how it is split. They are
    # kept in Python, beside the options, and pickle with the data source.
    # `_partition` is set only on a source made by `partition(i)`.
    _regions = None
    _partitioning: tuple[int | None, int | None] | None = None
    _partition: Partition | None = None
    _planned: list[Partition] | None = None

    def with_regions(self, regions: RegionDecl) -> Self:
        """The same data source, reading only the records of ``regions``.

        Parameters
        ----------
        regions : str, tuple, Region, table, list, Unplaced or None
            What to read. See Notes.

        Returns
        -------
        same type as self
            A data source of the same type, reading only ``regions``. The
            file is not opened again.

        Raises
        ------
        ValueError
            If this data source is one partition of another. If a
            coordinate is bad. If a region names a contig that the file
            cannot hold: see Notes. If the format's records have no
            positions, as in FASTA and FASTQ. If ``regions`` is
            :func:`oxbow.unplaced` and the file is not an alignment file.
            On a :class:`CramFile` without its index, if ``regions`` is
            anything other than ``None`` or :func:`oxbow.unplaced`.
        TypeError
            If ``regions``, or an item of a list, is of none of the forms
            in Notes.

        Notes
        -----
        The regions can be given in these forms:

        * ``None``: every record, in file order. This removes a
          declaration.
        * A string such as ``"chr1:10,001-11,000"`` (1-based and closed,
          as samtools reads it) or ``"chr1"``.
        * A ``(chrom, start, end)`` tuple (0-based and half-open). A tuple
          is always one interval, never a collection. A tuple that does
          not have the form ``(chrom, start, end)``, with a str chrom and
          int coordinates, such as ``("chr1", "chr2")``, raises
          TypeError. Bad coordinate values, such as a negative start,
          raise ValueError, as for any interval. A collection is a list,
          a table or a region.
        * A region made by :func:`oxbow.union`.
        * A table of intervals, with ``chrom``, ``start`` and ``end``
          columns, as :func:`oxbow.union` reads it.
        * A list of any of these, or an iterator such as a generator.
        * :func:`oxbow.unplaced`: the unplaced records of an alignment
          file. It cannot be an item of a list.

        Every form other than ``None`` and :func:`oxbow.unplaced` is the
        union of its intervals, as :func:`oxbow.union` makes it. Every
        record that intersects the union is read once, in file order. A
        list is not read item by item: items that overlap or repeat read
        their records once, and the order of the items does not change the
        result.

        The coordinates are checked when ``with_regions`` is called, and a
        bad one raises ValueError. A string is split at its first ``:``,
        and is never checked against the file's contigs. So a contig name
        that contains ``:`` must be given as a tuple.

        A file without an index reads the declared regions by reading the
        whole file once and keeping the records that overlap them, with a
        warning.

        A :class:`CramFile` reads regions only through its index. Without
        the index, ``with_regions`` raises ``ValueError`` for any region
        other than :func:`oxbow.unplaced`.

        A contig that the file's contig list leaves out is checked against
        that list only when the list is complete. The list is complete
        when the format stores each record's contig as an ID (BAM, CRAM,
        BCF, bigWig, bigBed), or when an index is in use. Then a region on
        such a contig raises ValueError ("unknown contig"). Otherwise, the
        header is not trusted, and the records on that contig are read.

        A declaration replaces the one before: ``with_regions("chr2")`` on
        a source that declares ``"chr1"`` reads only ``"chr2"``.

        Examples
        --------
        ::

            bam.with_regions("chr1:10,001-11,000").read()
            bam.with_regions(["chr1:1-1,000", ("chr2", 0, 500)]).read()
            bam.with_regions(peaks_table).read()
            bam.with_regions(ox.unplaced()).read()
        """
        self._check_not_partition("with_regions")
        if regions is not None and not self._capabilities["regions"]:
            raise ValueError(
                f"{type(self).__name__} reads no regions: {self._no_regions_reason()}"
            )
        value = _declared(regions)
        if isinstance(value, Unplaced) and not self._capabilities["unplaced"]:
            raise ValueError(
                f"{type(self).__name__} has no unplaced records; only an "
                "alignment file does"
            )
        if isinstance(value, Region):
            # An unknown contig on a complete list raises here, not at the read.
            self._core.check_declared(json.dumps(_query_of(value)))
        if (
            value is not None
            and not isinstance(value, Unplaced)
            and self._lacks_index()
        ):
            warnings.warn(
                f"{self._source.describe()} has no index, so reading the "
                "declared regions reads the whole file once and keeps the "
                "records that overlap them",
                stacklevel=2,
            )
        return self._declare(_regions=value)

    @property
    def _capabilities(self) -> dict[str, bool]:
        """What the format's records allow, as the core reports it:
        ``{"regions": bool, "unplaced": bool}``."""
        from . import _core

        return _core.capabilities(self._format)

    def _no_regions_reason(self) -> str:
        """Why the format reads no regions, for the error. A format whose
        records hold parts of something else says how to read those."""
        return "its records have no positions"

    def _lacks_index(self) -> bool:
        """Whether the file reads regions without an index, and so warns
        at :meth:`with_regions`."""
        return not self.has_index

    @property
    def regions(self) -> Region | Unplaced | None:
        """What :meth:`with_regions` declared.

        It is a :class:`oxbow.Region`, :func:`oxbow.unplaced`, or None for
        every record.
        """
        return self._regions

    def with_partitions(
        self, n: SupportsIndex | None = None, *, min_bytes: SupportsIndex | None = None
    ) -> Self:
        """The same data source, with a declared split for parallel reads.

        The declaration says into how many partitions a read is split, at
        most. It plans nothing: each consumer plans when it reads, and uses
        its own defaults for what is not declared.

        Parameters
        ----------
        n : int, optional
            The most partitions of the placed records, at least 1. The
            unplaced records of an indexed alignment file, if it has any,
            are one more partition. By default, each consumer's own.
        min_bytes : int, optional
            The smallest compressed size of a partition, as the index
            estimates it, at least 0. A read gets fewer partitions when
            they would be smaller. By default, each consumer's own.

        Returns
        -------
        same type as self
            A data source of the same type, with the declaration.
            ``with_partitions()`` with no arguments removes the declaration.

        Raises
        ------
        ValueError
            If this data source is one partition of another. If ``n`` is
            less than 1 or ``min_bytes`` is less than 0.
        TypeError
            If ``n`` or ``min_bytes`` is not an int, or is a bool.
        NotImplementedError
            On a :class:`CramFile`, which makes no partitions.

        Notes
        -----
        A declaration replaces the one before. An argument that is not
        given takes its default, not the current value.

        :meth:`partition` and :attr:`num_partitions` plan with the
        declaration, and so do :meth:`to_dask` and :meth:`to_polars`.
        :meth:`read` and :meth:`scan` always read serially, in one
        partition. A region is never split in a way that changes which
        records are read.
        """
        self._check_not_partition("with_partitions")
        self._check_partitions()
        if n is not None:
            n = _count(n, "n", 1)
        if min_bytes is not None:
            min_bytes = _count(min_bytes, "min_bytes", 0)
        value = None if n is None and min_bytes is None else (n, min_bytes)
        return self._declare(_partitioning=value)

    @property
    def partitioning(self) -> dict[str, int | None] | None:
        """What :meth:`with_partitions` declared, as ``{"n", "min_bytes"}``.

        It is None when nothing is declared.
        """
        if self._partitioning is None:
            return None
        n, min_bytes = self._partitioning
        return {"n": n, "min_bytes": min_bytes}

    @property
    def num_partitions(self) -> int:
        """The number of partitions in the plan of the declarations.

        Without a declared ``n``, the plan has one partition. An indexed
        alignment file with unplaced records has one more partition, which
        holds them. The plan is made once and kept. On a :class:`CramFile`, which makes no
        partitions, it raises ``NotImplementedError``.
        """
        if self._partition is not None:
            return 1
        self._check_partitions()
        return len(self._plan_declared())

    def partition(self, i: SupportsIndex) -> Self:
        """One partition of the plan of this data source's declarations.

        Parameters
        ----------
        i : int
            The partition's position in the plan. A negative ``i`` counts
            from the end.

        Returns
        -------
        same type as self
            A data source of the same type, reading only that partition. It
            pickles with the partition's parts, so a worker reads it without
            planning again. Its declarations cannot be changed: every
            ``with_*`` method on it raises ``ValueError``.

        Raises
        ------
        IndexError
            If the plan has no such partition.
        TypeError
            If ``i`` is not an int, or is a bool.
        NotImplementedError
            On a :class:`CramFile`, which makes no partitions.

        Examples
        --------
        ::

            src = bam.with_regions(windows).with_partitions(8)
            tables = [src.partition(i).read() for i in range(src.num_partitions)]
        """
        i = _index(i, "i")
        if self._partition is not None:
            if i in (0, -1):
                return self
            raise IndexError(f"partition {i} of 1")
        self._check_partitions()
        planned = self._plan_declared()
        try:
            p = planned[i]
        except IndexError:
            raise IndexError(f"partition {i} of {len(planned)}") from None
        return self._at(p)

    def _at(self, p: Partition) -> Self:
        """This data source, reading only ``p``."""
        return self._declare(_partition=p)

    @overload
    def _declare(self, cls: None = None, **changes: object) -> Self: ...

    @overload
    def _declare(self, cls: type[_T], **changes: object) -> _T: ...

    def _declare(self, cls: type | None = None, **changes: object) -> Any:
        """This data source under other declarations, as a ``cls`` (by
        default, its own class). The copy shares the opened file and the
        core table; it does not go through pickling."""
        new = object.__new__(cls or type(self))
        new.__dict__.update(self.__dict__)
        new.__dict__.update(changes)
        new._planned = None
        return new

    def _check_partitions(self) -> None:
        if self._no_partitions is not None:
            raise NotImplementedError(
                f"{type(self).__name__} makes no partitions: {self._no_partitions}"
            )

    def _check_not_partition(self, method: str) -> None:
        if self._partition is not None:
            raise ValueError(
                f"{method} on one partition of a data source; a partition's "
                "declarations are fixed"
            )

    def _core_query(self) -> dict[str, object] | str | None:
        """The core's query for the declarations: None for every record,
        ``"*"`` for the unplaced records, ``{"declared": ...}`` for
        declared regions."""
        r = self._regions
        if r is None or isinstance(r, Unplaced):
            return None if r is None else "*"
        return {"declared": _query_of(r)}

    def _plan(
        self, n: int, min_bytes: int = 0, *, exact: bool = True
    ) -> list[Partition]:
        """The partitions of the declared regions, with at most ``n``
        partitions of at least ``min_bytes`` each."""
        self._check_partitions()
        self._check_size()
        size = self._source.size
        options = {
            "n": int(n),
            "min_partition_bytes": int(min_bytes),
            "exact": exact,
            "file_size": size,
        }
        # CramFile overrides scan and makes no partitions, so a CramTable
        # never reaches here.
        table = cast("_Scannable", self._core)
        planned = table.plan(
            json.dumps(self._core_query()),
            json.dumps(options),
            self._source.read_ranges,
        )
        return [Partition(p, size) for p in planned]

    def _plan_declared(self) -> list[Partition]:
        """The plan of the declarations, with 1 partition and no minimum
        size by default; made once."""
        if self._planned is None:
            n, min_bytes = self._partitioning or (None, None)
            self._planned = self._plan(n or 1, min_bytes or 0)
        return self._planned

    def _default_partitioning(self, min_bytes: int) -> tuple[int, int]:
        """The ``(n, min_bytes)`` to plan with for a consumer that reads in
        parallel (Polars, Dask): what :meth:`with_partitions` declared, with
        no limit on ``n`` by default, and the consumer's ``min_bytes`` when
        nothing is declared."""
        n, declared = self._partitioning or (None, min_bytes)
        return n or 1 << 20, declared or 0

    def scan(
        self,
        *args: Never,
        columns: list[str] | tuple[str, ...] | NameArray | None = None,
        batch_size: SupportsIndex | None = None,
        limit: SupportsIndex | None = None,
    ) -> pa.RecordBatchReader:
        """Read the declared records as a stream of batches.

        Parameters
        ----------
        columns : list, tuple or NumPy array of str, optional
            The columns to read, in this order. By default, every column of
            :attr:`schema`. Only the requested columns are decoded.
        batch_size : int, optional
            The most rows in each batch, at least 1. By default, the file's
            ``batch_size``.
        limit : int, optional
            Stop after this many records in all, at least 0. With a small
            limit, the file is also fetched and decoded in small steps.

        Returns
        -------
        pyarrow.RecordBatchReader
            The batches. The reader exports ``__arrow_c_stream__``, so
            Polars, DuckDB and nanoarrow can consume it directly. A
            consumer through ``__arrow_c_stream__`` sees an I/O failure of
            the source as an I/O error. It sees a ``KeyboardInterrupt`` of
            the source as an error with the same message, such as
            ``pyarrow.ArrowInvalid``. Iterated in Python, the reader raises
            the source's own exception.

        Raises
        ------
        TypeError
            If a region is passed as a positional argument. Declare it with
            :meth:`with_regions` instead. If ``batch_size`` or ``limit`` is
            not an int, or is a bool. If ``columns`` is a string, or is not
            a list of names.
        ValueError
            If ``columns`` names a column that :attr:`schema` does not have,
            or names one twice. If ``batch_size`` is less than 1, or
            ``limit`` is less than 0. If the file's data is corrupt, which
            is found during the read.
        OSError
            If the source fails while the records are read.

        Notes
        -----
        The records are those that :meth:`with_regions` declares, or every
        record of the file, each once, in file order. On a source made by
        :meth:`partition`, the records are those of the partition.

        The read is serial, whatever :meth:`with_partitions` declares.
        """
        _no_region(args, "scan")
        if self._partition is not None:
            self._check_partition(self._partition)
            return self._scan_partition(
                self._partition._json(), columns, batch_size, limit
            )
        return self._scan_query(self._core_query(), columns, batch_size, limit)

    def _scan_partition(
        self,
        partition: dict[str, object],
        columns: Iterable[str] | None,
        batch_size: SupportsIndex | None,
        limit: SupportsIndex | None,
    ) -> pa.RecordBatchReader:
        """The scan of one partition of a plan of this data source's
        declarations. A partition of declared regions is read with the
        declaration, which the core needs for a table without an index."""
        query = {"partition": partition}
        if isinstance(declared := self._core_query(), dict):
            query |= declared
        return self._scan_query(query, columns, batch_size, limit)

    def read(
        self,
        *args: Never,
        columns: list[str] | tuple[str, ...] | NameArray | None = None,
        batch_size: SupportsIndex | None = None,
        limit: SupportsIndex | None = None,
    ) -> pa.Table:
        """Read the declared records into a table.

        Parameters
        ----------
        columns : list, tuple or NumPy array of str, optional
            The columns to read, in this order. By default, every column of
            :attr:`schema`. Only the requested columns are decoded.
        batch_size : int, optional
            The most rows in each batch, at least 1. By default, the file's
            ``batch_size``.
        limit : int, optional
            Stop after this many records in all, at least 0. With a small
            limit, the file is also fetched and decoded in small steps.

        Returns
        -------
        pyarrow.Table
            The records, in the order :meth:`scan` gives them.

        Raises
        ------
        TypeError
            If a region is passed as a positional argument. Declare it with
            :meth:`with_regions` instead. If ``batch_size`` or ``limit`` is
            not an int, or is a bool. If ``columns`` is a string, or is not
            a list of names.
        ValueError
            If ``columns`` names a column that :attr:`schema` does not have,
            or names one twice. If ``batch_size`` is less than 1, or
            ``limit`` is less than 0. If the file's data is corrupt, which
            is found during the read.
        OSError
            If the source fails while the records are read.
        """
        _no_region(args, "read")
        return self.scan(columns=columns, batch_size=batch_size, limit=limit).read_all()

    def _check_partition(self, p: Partition) -> None:
        size = self._source.size
        if p.file_size is not None and size is not None and p.file_size != size:
            raise ValueError(
                f"this partition was made from a file of {p.file_size:,} bytes, "
                f"and {self._source.describe()} has {size:,}; plan the partitions "
                "from this data source"
            )

    # Pickling: a data source pickles as its byte source, its declarations,
    # its companions and its opening's snapshot (the bytes the opening
    # fetched). It opens again from the snapshot where it is unpickled, so
    # unpickling fetches nothing. The extension's objects do not pickle and
    # are left out. Copies made by `with_*` do not go through pickling (see
    # `_declare`).
    _NATIVE = ("_opened", "_core", "_file")

    def __getstate__(self) -> dict[str, object]:
        return {k: v for k, v in self.__dict__.items() if k not in self._NATIVE}

    def __setstate__(self, state: dict[str, object]) -> None:
        from . import _core

        self.__dict__.update(state)
        self._opened = _core.reopen(self._format, self._snapshot)
        # The file may have changed since the snapshot was taken: the first
        # scan compares its size (see `_scan_options`).
        self._unchecked = True
        self._make()

    def _check_size(self) -> None:
        """Raise if the file is not the size the opening found, once, after
        unpickling."""
        if not self.__dict__.pop("_unchecked", False):
            return
        want, have = self._opened.size(), self._source.size
        if want is not None and have is not None and want != have:
            raise ValueError(
                f"{self._source.describe()} has {have:,} bytes, and the file "
                f"was {want:,} bytes when this data source opened it; it has "
                "changed, so open it again"
            )

    def _discover(self, scan_rows: SupportsIndex | None) -> list[FieldDecl]:
        """The undeclared keys in the catch-all column, as declarations in
        the common form, from the core's discovery. ``scan_rows`` is how
        many records to read; ``None`` (or ``-1``) reads the whole file,
        building only the catch-all column. A key seen with more than one
        type is left out, with a warning, to stay in the catch-all.

        The core plans which records are read: with an index, the records
        of each contig in the order of :attr:`contigs`, then the unplaced
        records, until ``scan_rows`` have been read; without one, the first
        ``scan_rows`` records of the file. The declared regions and
        partition are not read; each read is declared here."""
        from . import _core

        d = _core.Discovery(self._format)
        probe = self._with_options(**{d.column: True})
        # scan_rows is an int or a NumPy integer, which compares and counts
        # as an int; the cast is for the checker only.
        scan_rows = cast("int | None", scan_rows)
        # A count past the core's u64 is more records than any file holds,
        # so it reads the whole file, as None does.
        rows = (
            None
            if scan_rows is None or scan_rows < 0 or scan_rows >= 2**64
            else int(scan_rows)
        )
        d.plan(
            self.contigs,
            rows,
            indexed=self.has_index,
            whole=True,
            unplaced=self._capabilities["unplaced"],
        )
        while (p := d.next_probe()) is not None:
            regions: Region | Unplaced | None
            if p["kind"] == "locus":
                regions = union((p["chrom"], p["start"], p["end"]))
            elif p["kind"] == "unplaced":
                regions = Unplaced()
            else:
                regions = None
            src = probe._declare(_regions=regions, _partition=None)
            for batch in src.scan(columns=[d.column], limit=p["limit"]):
                d.add(batch)
        found = d.finish()
        for c in found["conflicts"]:
            warnings.warn(
                f"{c['name']} has more than one type in the records read "
                f"({', '.join(c['types'])}); it stays in {d.column}",
                stacklevel=_outside_package(),
            )
        return found["fields"]

    def _engine_declarations(self, engine: str) -> dict[str, Any]:
        """The declarations as a query engine takes them:
        ``min_partition_bytes`` (the declared ``min_bytes``), ``partitions``
        (the declared ``n``), and ``regions`` (the intervals of the
        declared region, each ``(chrom, start, end)``, 0-based and
        half-open, with ``None`` for an open end; each engine writes them
        in its own form). A partition, and the
        unplaced records, are not passed to an engine, so they raise rather
        than being ignored."""
        if self._partition is not None:
            raise NotImplementedError(
                f"{engine} does not read one partition of a data source; "
                "use read(), to_polars() or to_dask()"
            )
        if isinstance(self._regions, Unplaced):
            raise NotImplementedError(
                f"{engine} does not read the unplaced records as a declaration; "
                "use read()"
            )
        n, min_bytes = self._partitioning or (None, None)
        r = self._regions
        return {
            "min_partition_bytes": min_bytes,
            "partitions": n,
            "regions": None if r is None else list(r._intervals),
        }

    def _engine_args(self) -> dict[str, Any]:
        """What a query engine's table needs besides the file's URL and its
        index: the format's kind, the options this file was opened with
        (a zoom level's included), and, by format, ``batch_size`` or a
        FASTA's ``gzi`` source. DataFusion's ``open_table`` takes these as they are."""
        return {
            "kind": self._format,
            "options": json.dumps(self._options),
            "batch_size": self.batch_size,
        }

    def to_pandas(
        self,
        *,
        columns: list[str] | tuple[str, ...] | NameArray | None = None,
        batch_size: SupportsIndex | None = None,
        limit: SupportsIndex | None = None,
    ) -> pd.DataFrame:
        """Read the declared records into a pandas DataFrame with Arrow types.

        Requires ``pandas``.

        Parameters
        ----------
        columns : list, tuple or NumPy array of str, optional
            The columns to read, in this order. By default, every column of
            :attr:`schema`. Only the requested columns are decoded.
        batch_size : int, optional
            The most rows in each batch, at least 1. By default, the file's
            ``batch_size``.
        limit : int, optional
            Stop after this many records in all, at least 0. With a small
            limit, the file is also fetched and decoded in small steps.

        Returns
        -------
        pandas.DataFrame
            The records of :meth:`read`, with every column an Arrow-backed
            pandas type (``pd.ArrowDtype``). Nested columns, such as a CIGAR
            as a list of structs or tags as a struct, stay Arrow types
            instead of becoming Python objects, and integers with nulls stay
            integers. The index is a plain range.

        Raises
        ------
        ImportError
            If ``pandas`` is not installed.
        TypeError
            If ``batch_size`` or ``limit`` is not an int, or is a bool. If
            ``columns`` is a string, or is not a list of names.
        ValueError
            If ``columns`` names a column that :attr:`schema` does not have,
            or names one twice. If ``batch_size`` is less than 1, or
            ``limit`` is less than 0. If the file's data is corrupt, which
            is found during the read.
        OSError
            If the source fails while the records are read.

        Notes
        -----
        pandas has no place for the metadata of the schema or of a field,
        or for whether a field is nullable, so these are not kept. In
        particular, a 1-based ``start`` (``coords="11"``) loses its
        ``composeq:base`` label, and nothing in the frame says which
        convention its positions use.

        For NumPy-backed types, call ``read().to_pandas()`` instead.
        """
        try:
            import pandas as pd
        except ImportError as e:
            raise ImportError("to_pandas needs the pandas package") from e
        table = self.read(columns=columns, batch_size=batch_size, limit=limit)
        return table.to_pandas(types_mapper=pd.ArrowDtype)

    @overload
    def to_polars(
        self,
        lazy: Literal[False] = False,
        *,
        columns: list[str] | tuple[str, ...] | NameArray | None = None,
        batch_size: SupportsIndex | None = None,
        limit: SupportsIndex | None = None,
        threads: SupportsIndex | None = None,
    ) -> pl.DataFrame: ...

    @overload
    def to_polars(
        self,
        lazy: Literal[True],
        *,
        columns: None = None,
        batch_size: SupportsIndex | None = None,
        limit: None = None,
        threads: SupportsIndex | None = None,
    ) -> pl.LazyFrame: ...

    @overload
    def to_polars(
        self,
        lazy: bool,
        *,
        columns: list[str] | tuple[str, ...] | NameArray | None = None,
        batch_size: SupportsIndex | None = None,
        limit: SupportsIndex | None = None,
        threads: SupportsIndex | None = None,
    ) -> pl.DataFrame | pl.LazyFrame: ...

    def to_polars(
        self,
        lazy: bool = False,
        *,
        columns: list[str] | tuple[str, ...] | NameArray | None = None,
        batch_size: SupportsIndex | None = None,
        limit: SupportsIndex | None = None,
        threads: SupportsIndex | None = None,
    ) -> pl.DataFrame | pl.LazyFrame:
        """Read the file as a Polars DataFrame or LazyFrame.

        Requires ``polars``.

        Parameters
        ----------
        lazy : bool, optional [default: False]
            Whether to return a LazyFrame, which reads nothing until it is
            collected.
        columns : list, tuple or NumPy array of str, optional
            The columns to read, in this order. By default, every column of
            :attr:`schema`. Only the requested columns are decoded.

            It is taken only with ``lazy=False``. On a LazyFrame, call
            ``select``.
        batch_size : int, optional
            The most rows in each batch, at least 1. By default, the file's
            ``batch_size``.
        limit : int, optional
            Stop after this many records in all, at least 0. With a small
            limit, the file is also fetched and decoded in small steps.

            It is taken only with ``lazy=False``. On a LazyFrame, call
            ``head``.
        threads : int, optional
            The number of threads that read a large file or region. By
            default, the number of CPUs. ``1`` reads one stream.

        Returns
        -------
        polars.DataFrame or polars.LazyFrame
            A DataFrame of the declared records, or with ``lazy=True`` a
            LazyFrame that reads them when it is collected.

        Raises
        ------
        TypeError
            If ``columns`` or ``limit`` is given with ``lazy=True``. If
            ``batch_size`` or ``limit`` is not an int, or is a bool. If
            ``columns`` is a string, or is not a list of names.
        ValueError
            If ``columns`` names a column that :attr:`schema` does not have,
            or names one twice. If ``batch_size`` is less than 1, or
            ``limit`` is less than 0. If the file's data is corrupt, which
            is found during the read.
        OSError
            If the source fails while the records are read.

        Notes
        -----
        A LazyFrame reads only the columns that the query uses, and stops at
        the query's row limit. Every filter is applied to the rows read, so
        the result is that of the same filter applied to :meth:`read`.

        A LazyFrame also turns the filter's bounds on ``chrom``, ``start``
        and ``end`` into a region, so that an indexed file reads only the
        records that the filter can keep. These bounds are understood:

        * ``<``, ``<=``, ``>``, ``>=`` and ``==`` between ``start`` or
          ``end`` and an integer, with the column on either side;
        * ``is_between`` on ``start`` or ``end`` with integer bounds;
        * ``chrom == "name"``;
        * a cast of ``chrom``, ``start`` or ``end`` in any of these;
        * ``&`` and ``|`` of these.

        Any other filter, such as ``is_in``, does not narrow the read. When
        the bounds name only contigs that the file's contig list does not
        hold, and the list is complete, nothing is read. :meth:`with_regions`
        says when the list is complete. On a file without an index, the
        bounds read the whole file, and no warning is given.

        The bounds become a region only when all of these hold:

        * no regions are declared with :meth:`with_regions`;
        * the data source is not a partition;
        * the format makes partitions, which :class:`CramFile` does not;
        * the query takes no row limit before the filter, as
          ``.head(n).filter(...)`` does.

        When regions are declared, the declared regions are read, and the
        filter is applied to their rows. A partition, the unplaced records
        of :func:`oxbow.unplaced` and a :class:`CramFile` are read as one
        stream, and the filter is applied to its rows.

        A query without a row limit is read in partitions, on ``threads``
        threads, when ``threads`` is greater than 1. By default, a partition
        holds about 16 MiB of compressed data. A declaration made with
        :meth:`with_partitions` sets the partitions instead. An ``n`` alone
        gives at most ``n`` partitions of the placed records, with no
        minimum size. The unplaced records of an indexed alignment file, if
        it has any, are one more partition. A ``min_bytes`` alone gives
        partitions of at least that size, with no limit on their number. The rows come out in the order of the
        partitions. For a file sorted by coordinate, that is the order of
        :meth:`read`. A query with a row limit, or with ``threads=1``, is
        read as one stream.

        Examples
        --------
        ::

            bam.to_polars(lazy=True).filter(
                (pl.col("chrom") == "chr1")
                & (pl.col("start") < 20_000)
                & (pl.col("end") > 10_000)
            ).select("name", "start").collect()
        """
        from ._polars import lazy_frame

        if lazy:
            for name, value, method in (
                ("columns", columns, "select"),
                ("limit", limit, "head"),
            ):
                if value is not None:
                    raise TypeError(
                        f"to_polars(lazy=True) takes no {name}; call "
                        f"{method}() on the LazyFrame"
                    )
        else:
            if columns is not None:
                from . import _core

                columns = _column_list(columns)
                _core.check_projection(self.schema, columns)
            if limit is not None:
                limit = _count(limit, "limit", 0)
        if batch_size is not None:
            _count(batch_size, "batch_size", 1)
        if columns == []:
            # A Polars frame with no columns keeps its rows only when it is
            # made from a table; a query that selects none gives no rows.
            import polars as pl

            # A pa.Table always gives a DataFrame; pl.DataFrame(table)
            # would rechunk.
            return cast(
                "pl.DataFrame",
                pl.from_arrow(
                    self.read(columns=[], batch_size=batch_size, limit=limit)
                ),
            )
        # batch_size and threads are ints or NumPy integers, which the
        # plugin uses as ints; the casts are for the checker only.
        frame = lazy_frame(
            self, cast("int | None", batch_size), cast("int | None", threads)
        )
        if lazy:
            return frame
        if columns is not None:
            frame = frame.select(columns)
        if limit is not None:
            # limit is an int here: the eager branch above converted it.
            frame = frame.head(cast("int", limit))
        return frame.collect()

    def to_dask(
        self,
        *,
        batch_size: SupportsIndex | None = None,
    ) -> dd.DataFrame:
        """Read the declared records as a Dask DataFrame.

        The frame has one Dask partition per planned partition.

        Requires ``dask[dataframe]``.

        Parameters
        ----------
        batch_size : int, optional
            The most rows in each batch, at least 1. By default, the file's
            ``batch_size``.

            Dask pushes the columns that a query uses into each read, so
            there is no ``columns`` argument.

        Returns
        -------
        dask.dataframe.DataFrame
            The declared records, read when the frame is computed.

        Raises
        ------
        TypeError
            If ``batch_size`` is not an int, or is a bool.
        ValueError
            If ``batch_size`` is less than 1.

        Notes
        -----
        The records are those that :meth:`with_regions` declares, split as
        :meth:`with_partitions` declares. Without a declaration, the
        partitions are about 32 MiB of compressed data each, however many
        that makes. Each record of a region is read by one partition.

        Dask does not push row filters into the read, so declare regions to
        read less of the file. The divisions are unknown, and the columns
        use Arrow-backed pandas types. With the distributed or process
        schedulers, the data source is sent to each worker and opened there
        once per process.
        """
        from ._dask import dask_frame

        if batch_size is not None:
            _count(batch_size, "batch_size", 1)
        return dask_frame(self, batch_size)

    def __dask_tokenize__(self) -> tuple[object, ...]:
        return (
            "oxbow",
            type(self).__name__,
            self._source.describe(),
            self._source.size,
            json.dumps(self._options, sort_keys=True, default=str),
            repr(self._regions),
            None
            if self._partition is None
            else json.dumps(self._partition._json(), sort_keys=True),
        )

    def to_duckdb(
        self,
        con: duckdb.DuckDBPyConnection | None = None,
        name: str | None = None,
    ) -> duckdb.DuckDBPyRelation:
        """Open the declared records as a DuckDB relation.

        Requires ``duckdb`` 1.3 or later.

        Parameters
        ----------
        con : duckdb.DuckDBPyConnection, optional
            The connection to make the relation in. By default, DuckDB's
            default connection, which ``duckdb.sql`` uses.
        name : str, optional
            A name to register the records under, so that SQL on the
            connection can refer to them. A view that has the name is
            replaced.

        Returns
        -------
        duckdb.DuckDBPyRelation
            A lazy relation over the records of :meth:`scan`. It can be
            queried any number of times, and each query reads the file again.

        Notes
        -----
        Only the columns that a query uses are decoded. A filter in the
        query does not narrow the read: DuckDB is given every declared
        record, one batch at a time. To read less of the file, declare the
        regions with :meth:`with_regions` first. The file is read serially,
        and :meth:`with_partitions` has no effect.

        DuckDB before 2.0 raises an error for some nested columns that hold
        nothing in the whole file, such as the tags of a file that has none,
        or the genotypes of a file without samples.

        Examples
        --------
        ::

            bam.with_regions("chr1").to_duckdb(name="reads")
            duckdb.sql("SELECT strand, count(*) FROM reads GROUP BY strand")
        """
        from ._duckdb import relation

        return relation(self, con, name)

    def to_datafusion(
        self,
        ctx: _SessionContext | None = None,
        name: str | None = None,
        *,
        storage_options: dict[str, str] | None = None,
        credentials: _Credentials | Literal["chain"] | None = None,
    ) -> _TableProvider:
        """Open the file as a DataFusion table, with the same options.

        Experimental: this method may change or be removed in any release.
        Requires the ``oxbow-datafusion`` package, which is not released yet and
        works with one major version of ``datafusion``.

        Parameters
        ----------
        ctx : datafusion.SessionContext, optional
            A session to register the table in, under ``name``.
        name : str, optional
            The name to register the table under. Required with ``ctx``.
        storage_options : dict, optional
            Settings for the object store, by ``object_store``'s names, such
            as ``access_key_id``, ``secret_access_key`` and
            ``session_token``. An unknown key is an error.
        credentials : callable or "chain", optional
            Where credentials come from. See Notes.

        Returns
        -------
        datafusion table provider
            The table, which a ``SessionContext`` can register.

        Notes
        -----
        The table reads the file again through ``object_store`` in Rust, so
        queries are split into partitions and decoded outside the GIL. It
        reads the regions that :meth:`with_regions` declares, and a filter
        on the locus applies to those records; it does not read others. A
        declared ``n`` from :meth:`with_partitions` takes the place of the
        session's ``target_partitions``. The
        file and its index must therefore have a path or URL: a local path,
        or an fsspec URL such as ``s3://`` or ``https://``. A data source
        made from bytes or a file object cannot be opened in DataFusion.

        The settings of an fsspec filesystem do not carry over. Requests to
        S3, GCS and Azure are unsigned unless credentials are given, so
        public data needs no settings. Credentials can be given in three
        ways:

        * As keys in ``storage_options``.
        * As a function of no arguments that returns ``(dict, expiry)``, the
          shape of Polars' ``credential_provider``, so that
          ``pl.CredentialProviderAWS(...)`` and the others can be passed as
          they are. The dict holds ``aws_access_key_id``,
          ``aws_secret_access_key`` and ``aws_session_token`` for S3;
          ``bearer_token`` for GCS; and one of ``account_key``,
          ``bearer_token`` or ``sas_token`` for Azure. ``expiry`` is in
          seconds since the epoch, or None. The function is called again a
          minute before the expiry.
        * As ``"chain"``, which uses the store's standard chain: environment
          variables, then web identity or container credentials, then
          instance metadata. Without ``"chain"``, the environment is not
          read.

        An S3 bucket's region is looked up when it is not given. An
        ``https://`` URL is read with plain range requests and keeps its
        query string, so a presigned URL works.
        """
        from ._datafusion import table_provider

        return table_provider(
            self,
            ctx,
            name,
            storage_options=storage_options,
            credentials=credentials,
            **self._engine_declarations("DataFusion"),
        )

    def __repr__(self) -> str:
        return f"{type(self).__name__}({self._source.describe()!r})"
