"""BED and generic interval data sources."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Literal, SupportsIndex, TypedDict, cast

from . import io as _io
from ._base import DataSource, FieldDecl, _entries
from .io import SourceLike

if TYPE_CHECKING:
    from ._core import BedTable, GenericTable


class _IntervalLayout(TypedDict):
    """How a generic interval file's lines are read, as
    :attr:`IntervalFile.layout` gives it; the columns are 1-based."""

    chrom_column: int
    start_column: int
    end_column: int | None
    zero_based: bool
    comment_prefix: str
    skip_lines: int
    delimiter: str


Field = tuple[str, str] | FieldDecl | None
"""One column of an :class:`IntervalFile`: a ``(name, type)`` pair with an
exact type, a :class:`oxbow.typing.FieldDecl`, or None to leave it out."""


def _column(entry: object) -> object:
    """One column declaration in the one form, ``{"name": ..., "type": ...,
    "list": ...}``, from an entry as :func:`oxbow._base._entries` stores it.

    A ``(name, type)`` pair keeps its exact type string (``"f32"``), and
    ``list`` is ``False`` unless the entry gives it. ``None``, for a column
    left out, stays ``None``.

    Some entries are left as they are, for the core to refuse with its own
    message. One is a pair whose type is a word of the common form other
    than ``"string"`` (``("p", "int")``). In a pair it has no width and is
    refused, but in a dict it would be read as Int64. The other is an entry
    that is neither a pair nor a dict with ``name``, ``type`` and at most
    ``list``.
    """
    if entry is None:
        return None
    if isinstance(entry, list) and len(entry) == 2:
        name, kind = entry
        if not isinstance(kind, str) or kind in _COMMON_WORDS:
            return entry
        return {"name": name, "type": kind, "list": False}
    if isinstance(entry, dict) and {"name", "type"} <= set(entry) <= {
        "name",
        "type",
        "list",
    }:
        return {
            "name": entry["name"],
            "type": entry["type"],
            "list": entry.get("list", False),
        }
    return entry


# The words of the common form whose meaning differs from an exact type:
# an exact type refuses them, and the common form reads them as a type.
_COMMON_WORDS = {"int", "float", "bool", "bytes"}


class BedFile(DataSource):
    """A BED file data source.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.

        It can be uncompressed, gzip or bgzip. The compression is detected
        automatically.
    index : str, os.PathLike, bytes, file-like or oxbow.io.Source, or False, optional
        The tabix (``.tbi``) or CSI (``.csi``) index. By default, the index is
        looked for beside the file, as ``<source>.tbi`` and then
        ``<source>.csi``. Pass ``False`` to skip the lookup and read the
        file without an index.
    bed_schema : str, optional [default: "bed3+"]
        Specifier string for typing the fields of BED records. See Notes.
        It is not named ``schema``, since :attr:`schema` is the Arrow schema
        of the output.
    fields : sequence, optional [default: ()]
        Additional attribute columns, declared in the order they appear in the
        file after the columns that ``bed_schema`` types. See Notes.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        BED text uses the ``"01"`` convention.
    batch_size : int, optional [default: 4096]
        The number of rows in each Arrow record batch when a read does not
        give one. It cannot be changed later.

    Notes
    -----
    With an index, a read of a region fetches only the parts of the file
    that hold the region, and :meth:`with_partitions` splits a read where
    the index allows. Without an index, a read of a region scans the whole
    file, and :meth:`with_regions` warns. A read without an index has one
    partition. :attr:`has_index` says whether an index is in use.
    :meth:`with_regions` gives the rule for contigs that the file does not
    list.

    Only a bgzip file can have an index.

    The BED schema specifier is a case-insensitive string of the form
    ``bedN[+[M]]``:

    * ``"bed6"``: include the first six standard fields and drop anything else.
    * ``"bed6+2"`` include the first six standard fields and include two
      extended fields as string columns named ``BED6+1`` and ``BED6+2``.
    * ``"bed3+"`` include the first three standard fields and store the untyped
      remainder as a tab-joined string in a column called ``rest``.

    The ``fields`` argument lets you declare additional attribute columns,
    in source order, as ``(name, type)`` with an exact type symbol
    (``"f32"``, ``"Int32"``, ``"uint"``, ``"i64[]"``) or in the common form
    ``{"name": ..., "type": float}``. The :attr:`fields` property gives
    them back as dicts, which ``fields=`` accepts.

    Names of certain known BED schemas are also recognized: ``"narrowPeak"``,
    ``"broadPeak"``, ``"gappedPeak"``, ``"bedGraph"``.

    :meth:`metadata` has no ``"header"`` entry. With an index,
    ``"index"`` holds ``unplaced``, the number of unplaced records that
    the index counts, and the fields of its tabix header: ``format``,
    ``zero_based``, ``chrom_column``, ``start_column``, ``end_column``,
    ``comment_prefix`` and ``skip_lines``.
    """

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: BedTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    _format = "bed"

    def __init__(
        self,
        source: SourceLike,
        index: SourceLike | Literal[False] | None = None,
        *,
        bed_schema: str = "bed3+",
        fields: Sequence[tuple[str, str] | FieldDecl] = (),
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ) -> None:
        super().__init__(_io.as_source(source), batch_size)
        self._options = {
            "schema": bed_schema,
            "fields": [_column(f) for f in _entries("fields", fields)],
            "coords": coords,
        }
        self._open({"index": index})

    @property
    def bed_schema(self) -> str:
        """The BED schema specifier this file was opened with.

        An example is ``"bed3+"``.
        """
        return self._options["schema"]

    @property
    def fields(self) -> list[FieldDecl]:
        """The additional columns this file was opened with, in file order.

        Each entry is a dict ``{"name": ..., "type": ..., "list": ...}``. A
        column declared as ``(name, type)`` keeps its exact type string,
        such as ``"f32"``. ``BedFile(source, bed_schema=bed.bed_schema,
        fields=bed.fields)`` gives the same schema as ``bed``.
        """
        # _column gives every entry in the common form.
        return [cast("FieldDecl", dict(f)) for f in self._options["fields"]]


class IntervalFile(DataSource):
    """A data source for any delimited text file of intervals.

    Each line holds a chromosome, a start and, optionally, an end, in any
    columns, and other columns that you declare by position. BED, GFF and
    VCF have their own data sources; this one is for everything else.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.

        It can be uncompressed, gzip or bgzip. The compression is detected
        automatically.
    index : str, os.PathLike, bytes, file-like or oxbow.io.Source, or False, optional
        The tabix (``.tbi``) or CSI (``.csi``) index. By default, the index is
        looked for beside the file, as ``<source>.tbi`` and then
        ``<source>.csi``. Pass ``False`` to skip the lookup and read the
        file without an index.
    fields : sequence
        The declaration of each column, by position: ``fields[i]`` declares
        column ``i + 1``. Each entry is a ``(name, type)`` pair, a dict in
        the common form, or ``None`` to leave the column out. Columns past
        the end of ``fields`` are left out too. See Notes.
    chrom_column : int, optional
        The column of the chromosome, counted from 1. By default, it is
        taken from the index. Required without an index.
    start_column : int, optional
        The column of the start, counted from 1. By default, it is taken
        from the index. Required without an index.
    end_column : int, optional
        The column of the end, counted from 1. By default, it is taken from
        the index. Without an end column, each line is a single position,
        and its end is its start plus one.
    zero_based : bool, optional
        Whether the file's starts are 0-based, as in BED, rather than
        1-based, as in GFF and VCF. By default, it is taken from the index,
        and without an index, starts are 0-based.
    comment_prefix : str, optional
        The character that starts a comment line, which is skipped. By
        default, it is taken from the index, or is ``"#"`` without one.
    skip_lines : int, optional
        The number of lines to skip at the start of the file, whatever they
        hold. By default, it is taken from the index, or is 0 without one.
    delimiter : str, optional [default: "\\t"]
        The character that separates columns. A tabix index can only be
        built for tab-delimited files.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        It is independent of ``zero_based``, which describes the file.
    batch_size : int, optional [default: 4096]
        The number of rows in each Arrow record batch when a read does not
        give one. It cannot be changed later.

    Notes
    -----
    With an index, a read of a region fetches only the parts of the file
    that hold the region, and :meth:`with_partitions` splits a read where
    the index allows. Without an index, a read of a region scans the whole
    file, and :meth:`with_regions` warns. A read without an index has one
    partition. :attr:`has_index` says whether an index is in use.
    :meth:`with_regions` gives the rule for contigs that the file does not
    list.

    Only a bgzip file can have an index.

    The output has ``chrom``, ``start`` and ``end`` columns, then
    the declared columns in file order. The locus columns cannot also be
    declared, so their entries in ``fields`` should be ``None``.

    A column is declared with an exact type, given as an Arrow name
    (``"Int32"``), a Rust-style name (``"i32"``) or an autoSql name
    (``"uint"``). A ``[]`` suffix (``"i64[]"``) reads a comma-separated
    list, and ``[N]`` a list of exactly ``N`` values. A column can also be
    declared in the common form ``{"name": ..., "type": int}``, where
    ``int`` is Int64 and ``float`` is Float64, with ``"list": True`` for a
    comma-separated list.

    :meth:`metadata` has no ``"header"`` entry. With an index,
    ``"index"`` holds ``unplaced``, the number of unplaced records that
    the index counts, and the fields of its tabix header: ``format``,
    ``zero_based``, ``chrom_column``, ``start_column``, ``end_column``,
    ``comment_prefix`` and ``skip_lines``.

    Examples
    --------
    A tab-delimited file of SNPs, with the chromosome, a 1-based position,
    an ID and a p-value, and no index::

        snps = IntervalFile(
            "snps.tsv",
            fields=[None, None, ("id", "str"), ("p", "f64")],
            chrom_column=1,
            start_column=2,
            zero_based=False,
            skip_lines=1,
        )
    """

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: GenericTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    _format = "tabix"

    def __init__(
        self,
        source: SourceLike,
        index: SourceLike | Literal[False] | None = None,
        *,
        fields: Sequence[Field],
        chrom_column: int | None = None,
        start_column: int | None = None,
        end_column: int | None = None,
        zero_based: bool | None = None,
        comment_prefix: str | None = None,
        skip_lines: int | None = None,
        delimiter: str | None = None,
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ) -> None:
        super().__init__(_io.as_source(source), batch_size)
        self._options = {
            "fields": [_column(f) for f in _entries("fields", fields, gaps=True)],
            "chrom_column": chrom_column,
            "start_column": start_column,
            "end_column": end_column,
            "zero_based": zero_based,
            "comment_prefix": comment_prefix,
            "skip_lines": skip_lines,
            "delimiter": delimiter,
            "coords": coords,
        }
        self._open({"index": index})

    @property
    def fields(self) -> list[FieldDecl | None]:
        """The column declarations this file was opened with, by position.

        Each entry is a dict ``{"name": ..., "type": ..., "list": ...}``, or
        ``None`` for a column left out. A column declared as
        ``(name, type)`` keeps its exact type string, such as ``"f64"``.
        ``fields=`` accepts this list back.
        """
        # _column gives every entry in the common form, or None.
        return [
            None if f is None else cast("FieldDecl", dict(f))
            for f in self._options["fields"]
        ]

    @property
    def layout(self) -> _IntervalLayout:
        """How lines are read, as a dict with the constructor's keywords.

        The keys are ``chrom_column``, ``start_column`` and ``end_column``
        (1-based; ``end_column`` is None when the file has no end column),
        ``zero_based``, ``comment_prefix``, ``skip_lines`` (the number of
        lines a whole read skips at the start of the file) and
        ``delimiter``.
        """
        return self._core.layout()
