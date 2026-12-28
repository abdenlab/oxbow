"""The type names that more than one module's signatures use.

This module imports no other oxbow module, so every module can import it
at runtime without a cycle. The modules do so, rather than importing the
names under ``TYPE_CHECKING``, so that ``typing.get_type_hints`` resolves
oxbow's own signatures; only the optional libraries' types are missing
(docs/python-api.md, "Type annotations").

The public home of these names is :mod:`oxbow.typing`, which re-exports
them and documents each alias. Three aliases are built from a class of
another module and live beside that class, for the same reason:
``SourceLike`` in :mod:`oxbow.io`, and ``RegionLike`` and ``RegionDecl``
in ``oxbow._regions``.
"""

import sys
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from typing import (
    TYPE_CHECKING,
    Literal,
    NotRequired,
    Protocol,
    SupportsIndex,
    TypeAlias,
    TypedDict,
)

import pyarrow as pa

if sys.version_info >= (3, 13):
    from types import CapsuleType
elif TYPE_CHECKING:
    # types.CapsuleType is 3.13+. typing_extensions is not a dependency,
    # so only the type checkers read it.
    from typing_extensions import CapsuleType
else:
    # Before 3.13 the capsule type has no public name. object stands in
    # at runtime, so that typing.get_type_hints resolves
    # ArrowStreamExportable.__arrow_c_stream__; the checkers see the
    # typing_extensions class above.
    CapsuleType = object

if sys.version_info >= (3, 12):
    from collections.abc import Buffer
elif TYPE_CHECKING:
    # collections.abc.Buffer is 3.12+; as with CapsuleType, only the type
    # checkers read typing_extensions.
    from typing_extensions import Buffer
else:
    # Before 3.12 a buffer has no runtime class to name. object stands in,
    # so that typing.get_type_hints resolves the read_ranges signatures.
    Buffer = object


class ArrowStreamExportable(Protocol):
    """An object that exports an Arrow stream through the PyCapsule interface.

    Examples are a pyarrow table, batch or reader, and a Polars or pandas
    DataFrame.
    """

    # CapsuleType, not object: pyarrow-stubs declares the parameter so on
    # pa.Table and pa.RecordBatch, and a wider parameter here would refuse
    # them.
    def __arrow_c_stream__(
        self, requested_schema: CapsuleType | None = None
    ) -> object: ...


class _DataFrameInterchange(Protocol):
    def __dataframe__(
        self, nan_as_null: bool = ..., allow_copy: bool = ...
    ) -> object: ...


# Documented in oxbow.typing.
TableLike: TypeAlias = (
    pa.Table
    | pa.RecordBatch
    | pa.RecordBatchReader
    | ArrowStreamExportable
    | _DataFrameInterchange
    | Mapping[str, object]
)


class NameArray(Protocol):
    # A NumPy array of names, which a selection and columns= take as they
    # take a list. A bare str is a Sequence[str], and is refused where a
    # list of names is meant, so these types list list and tuple and this
    # protocol, not Sequence[str]. A str has no __array__, so it is not
    # one. numpy is not a dependency, so its types are not named.
    #
    # A known limit: any ndarray matches this protocol, because numpy
    # types ndarray.__iter__ as returning Any, so Iterator[str] narrows
    # nothing. Only a 1-d array of strings works at runtime; a 0-d array
    # (np.array("DP")) or an array of numbers type-checks and is refused
    # when the call runs. Saying more needs numpy.typing.
    def __array__(self) -> object: ...

    def __iter__(self) -> Iterator[str]: ...


class Exclude(TypedDict):
    """Every key but these: ``{"exclude": ["DP", "AF"]}``.

    The names are a list, a tuple or a NumPy array of strings. The type
    is not ``Sequence[str]``, because a bare string is one, and the
    runtime refuses a bare string.
    """

    exclude: list[str] | tuple[str, ...] | NameArray


class FieldDecl(TypedDict):
    """One key or column in the common declaration form.

    An example is ``{"name": "NM", "type": "int", "list": False}``.
    ``type`` is ``"string"``, ``"int"``, ``"float"``, ``"bool"`` or
    ``"bytes"``, or the builtin type itself (``int``). BED and interval
    fields also take an exact type string, such as ``"f32"``. ``list`` is
    ``False`` when it is left out. The properties that give a declaration
    back (``tags``, ``info_fields`` and the others) give it in this form.
    """

    name: str
    type: str | type[str] | type[int] | type[float] | type[bool] | type[bytes]
    list: NotRequired[bool]


# Documented in oxbow.typing.
Selection: TypeAlias = (
    bool | Literal["*"] | list[str] | tuple[str, ...] | NameArray | Exclude
)


class KernelReport(TypedDict):
    """The counts of input rows that a kernel state left out or changed:
    rows on a contig outside the grid's contigs (``unknown_contig``), rows
    cut to their contig (``clipped``), and rows with a null ``chrom``,
    ``start`` or ``end`` (``null_locus``). Private: a call gives them as
    one warning."""

    unknown_contig: int
    clipped: int
    null_locus: int


class SeekableReader(Protocol):
    """A binary file object that reads and seeks.

    :class:`oxbow.io.FileLike` and the function of :class:`oxbow.io.Opener`
    need one. Examples are an open file, an ``io.BytesIO``, and a ``gzip``
    or ``zipfile`` member. ``tell`` is needed for the file's size, which
    every scan reads.
    """

    def read(self, size: int = ..., /) -> bytes:
        """Read up to ``size`` bytes from the current position.

        Parameters
        ----------
        size : int, optional
            The most bytes to read. A negative or missing ``size`` reads to
            the end of the file.

        Returns
        -------
        bytes
            The bytes read. They are fewer than ``size`` at the end of the
            file.
        """
        ...

    def seek(self, offset: int, whence: int = ..., /) -> int:
        """Move the current position.

        Parameters
        ----------
        offset : int
            The new position, counted as ``whence`` says.
        whence : int, optional
            ``0`` (the default) counts from the start of the file, ``1``
            from the current position, and ``2`` from the end.

        Returns
        -------
        int
            The new position, counted from the start of the file.
        """
        ...

    def tell(self) -> int:
        """Return the current position, counted from the start of the file."""
        ...


class SourceKnobs(TypedDict, total=False):
    """The settings of every :mod:`oxbow.io` adapter, as keywords.

    The settings say how the file is read. They do not change what it
    holds. See :class:`oxbow.io.Source`.
    """

    block_size: SupportsIndex | None
    merge_gap: SupportsIndex | None
    group: SupportsIndex | None
    window: SupportsIndex | None


class RangeReader(Protocol):
    # An object with its own read_ranges, used as a source as it is. It may
    # report the file's length as a size attribute. Without one, it must
    # answer every range in full up to the end of the file, since a short
    # answer is taken as the end of the file (oxbow.io.Source.read_ranges).
    # Each answer is a buffer of bytes, such as bytes or a memoryview.
    def read_ranges(self, ranges: Sequence[tuple[int, int]], /) -> Iterable[Buffer]: ...


class FsspecFileSystem(Protocol):
    # An fsspec filesystem, by the method that oxbow.io.as_source tests.
    # fsspec is untyped, so its class would tell a checker nothing more.
    cat_ranges: Callable[..., object]


# Documented in oxbow.typing.
Interval: TypeAlias = tuple[str, SupportsIndex, SupportsIndex | None]

# Documented in oxbow.typing.
Contigs: TypeAlias = (
    Sequence[tuple[str, SupportsIndex | None]] | Mapping[str, SupportsIndex | None]
)
