"""GFF3 and GTF data sources."""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal, Self, SupportsIndex, TypeAlias, cast

from . import io as _io
from ._base import DataSource, Discover, FieldDecl, _selection
from ._types import NameArray, Selection
from .io import SourceLike

if TYPE_CHECKING:
    from ._core import GxfTable

# One attribute: a name, a (name, type) pair or a declaration dict.
_GxfEntry: TypeAlias = str | tuple[str, str] | FieldDecl
# A list or a tuple, not a Sequence, since a bare str is a Sequence[str] and
# is refused at runtime. A list is invariant, so the lists of one kind of
# entry are listed beside the mixed one, and a NumPy array of names is
# taken as a list. "*" and an exclusion are left out:
# GFF and GTF attributes have no header that declares them.
Attributes: TypeAlias = (
    bool
    | Discover
    | list[str]
    | list[tuple[str, str]]
    | list[FieldDecl]
    | list[_GxfEntry]
    | tuple[_GxfEntry, ...]
    | NameArray
)


class _GxfFile(DataSource):
    """What the GFF3 and GTF data sources share: the attribute declaration,
    directives, and attribute discovery."""

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: GxfTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    def __init__(
        self,
        source: SourceLike,
        index: SourceLike | Literal[False] | None = None,
        *,
        attributes: Attributes = False,
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ):
        super().__init__(_io.as_source(source), batch_size)
        self._options = {
            "attributes": self._attributes(attributes),
            "attributes_other": False,
            "coords": coords,
        }
        self._open({"index": index})

    def _directives(self) -> list[str]:
        if getattr(self, "_directive_lines", None) is None:
            opening = self._opened.directives()
            _io._drive(opening, self._source)
            # The directives opening gives strings.
            self._directive_lines = cast("list[str]", opening.result())
        return self._directive_lines

    def _header_metadata(self) -> dict[str, list[str]]:
        """``directives``: the directive lines before the first feature, in
        file order, as a list of strings. These are every ``##`` line except
        ``###``, and Ensembl's ``#!`` lines. They are read from the start of
        the file on first use."""
        return {"directives": self._directives()}

    def _attributes(self, value):
        """The ``attributes=`` selection as the core reads it. An entry
        that gives a type other than a string, or a list of strings, raises
        ``ValueError`` naming the argument and the key."""
        selection = _selection("attributes", value)
        if isinstance(selection, list):
            fmt = self._format.upper()
            for spec in selection:
                if isinstance(spec, dict) and "type" in spec:
                    name, kind = spec.get("name", spec.get("key")), spec["type"]
                    ok = kind == "string"
                    hint = 'Give "type": "string", with "list": True for a list of strings.'
                elif isinstance(spec, list) and len(spec) == 2:
                    name, kind = spec
                    ok = kind in ("string", "list")
                    hint = 'The kind of an attribute is "string" or "list".'
                else:
                    continue
                if not ok:
                    raise ValueError(
                        f"attributes: {fmt} cannot hold {name!r} as {kind!r}. {hint}"
                    )
        return selection

    @property
    def attributes(self) -> list[FieldDecl] | Literal[False]:
        """The attribute keys read into the ``attributes`` struct, in its order.

        It is ``False`` when the column is left out.

        Each key is a declaration in the common form, ``{"name": ...,
        "type": "string", "list": ...}``. :meth:`with_attributes` accepts
        the list back and makes the same column.
        """
        return self._keys_of("attributes", "attributes")

    def discover_attributes(self, scan_rows: SupportsIndex = 1024) -> list[FieldDecl]:
        """Find the attribute keys that records carry beyond the declared ones.

        Parameters
        ----------
        scan_rows : int, optional [default: 1024]
            The number of records to read. ``-1`` reads the whole file.
            With an index, the first records are those of each contig in
            the order of ``contigs``.
            Without an index, they are the first records of the file. The
            declared regions do not limit the records read.

        Returns
        -------
        list of dict
            One declaration per key, in the common form
            ``{"name": ..., "type": "string", "list": ...}``. A key is a
            list when some record gives it more than once. Pass the result
            to :meth:`with_attributes`.

        Notes
        -----
        The keys that fill ``id`` and ``parent_ids`` in a GFF3 file, ``ID``
        and ``Parent``, are not returned.
        """
        return self._discover(scan_rows)

    def with_attributes(
        self,
        attributes: Attributes = True,
        *,
        undeclared: Selection = False,
    ) -> Self:
        """The same file with another attribute declaration.

        The new declaration replaces the whole attribute group. An argument
        that is not given takes its default, not the reader's current value.

        Parameters
        ----------
        attributes : bool, sequence, or Discover, optional [default: True]
            The attribute keys to read, in the same forms as the
            ``attributes`` argument of the constructor. ``True`` discovers
            the keys in the first 1,024 records, as ``ox.discover(1024)``
            does. ``False`` leaves the ``attributes`` column out. ``[]``
            gives an ``attributes`` struct with no fields.
        undeclared : bool, str, list of str, or dict, optional [default: False]
            Which undeclared keys to gather into the ``attributes_other``
            column, a list of ``key``-``value`` pairs. ``True`` or ``"*"``
            gathers every undeclared key. A list gathers only the keys it
            names. ``{"exclude": [...]}`` gathers every undeclared key except
            those. ``False`` leaves the column out.

        Returns
        -------
        same type as self
            A new data source over the same file. It shares the parsed
            index, so the only cost is parsing the header again.

        Raises
        ------
        ValueError
            If this data source is one partition of another.

        Examples
        --------
        ::

            gff.with_attributes()                  # discover, from 1,024 records
            gff.with_attributes(ox.discover(-1))   # discover, from the whole file
            gff.with_attributes(["gene_name", ("tag", "list")])
            gff.with_attributes(False, undeclared=True)  # every key, as text
        """
        self._check_not_partition("with_attributes")
        return self._with_options(
            attributes=self._attributes(attributes),
            attributes_other=_selection("undeclared", undeclared),
        )


class GffFile(_GxfFile):
    """A GFF3 file data source.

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
    attributes : bool, sequence, or Discover, optional [default: False]
        The attribute keys to read into fields of the ``attributes`` struct.
        By default, the ``attributes`` column is left out. ``True`` discovers
        the keys in the first 1,024 records, and ``ox.discover(n)`` in the
        first ``n``. A list declares exactly those keys, in its order; see
        Notes. ``[]`` gives an ``attributes`` struct with no fields. ``"*"``
        raises ``ValueError``, since the file declares no keys.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        GFF3 text uses the ``"11"`` convention.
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

    The ``ID`` and ``Parent`` attributes are always read into the ``id``
    and ``parent_ids`` columns. They need no declaration, and are not
    gathered into ``attributes_other``.

    The file does not declare its attribute keys, so attributes are not
    read into typed fields unless you declare them. Each key is declared
    as a string, ``"gene_name"``, for one value, or as a pair
    ``("Dbxref", "list")`` for a key that a record can give more than once.
    A key can also be declared in the common form
    ``{"name": "gene_name", "type": str}``, with ``"list": True`` for a
    list. Attribute values are always strings. ``"*"`` is an error, since
    there is no header to expand it from.

    The constructor takes no catch-all. To gather undeclared keys into the
    ``attributes_other`` column, use ``with_attributes(..., undeclared=...)``.

    To find out which keys a file uses, use :meth:`discover_attributes`.
    ``attributes=True``, or :meth:`with_attributes` with no arguments,
    discovers the keys and declares them::

        gff = GffFile("genes.gff3.gz", attributes=True)
        gff = GffFile("genes.gff3.gz").with_attributes()

    :meth:`metadata` gives ``"header"`` with one key, ``directives``:
    the directive lines before the first feature, as a list of strings.
    With an index, ``"index"`` holds ``unplaced``, the number of
    unplaced records that the index counts, and the fields of its tabix
    header: ``format``, ``zero_based``, ``chrom_column``,
    ``start_column``, ``end_column``, ``comment_prefix`` and
    ``skip_lines``.
    """

    _format = "gff"


class GtfFile(_GxfFile):
    """A GTF file data source.

    GTF records are read into the same schema as GFF3 records.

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
    attributes : bool, sequence, or Discover, optional [default: False]
        The attribute keys to read into fields of the ``attributes`` struct.
        By default, the ``attributes`` column is left out. ``True`` discovers
        the keys in the first 1,024 records, and ``ox.discover(n)`` in the
        first ``n``. A list declares exactly those keys, in its order; see
        Notes. ``[]`` gives an ``attributes`` struct with no fields. ``"*"``
        raises ``ValueError``, since the file declares no keys.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        GTF text uses the ``"11"`` convention.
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

    The ``id`` and ``parent_ids`` columns are filled from ``gene_id`` and
    ``transcript_id``, according to the feature type. A gene's ``id`` is its
    ``gene_id``. A transcript's ``id`` is its ``transcript_id``, and its
    parent is its ``gene_id``. Other features have no ``id``, and their
    parent is their ``transcript_id``. The keys used this way are not
    gathered into ``attributes_other``, but they can still be declared.

    The file does not declare its attribute keys, so attributes are not
    read into typed fields unless you declare them. Each key is declared
    as a string, ``"gene_name"``, for one value, or as a pair
    ``("Dbxref", "list")`` for a key that a record can give more than once.
    A key can also be declared in the common form
    ``{"name": "gene_name", "type": str}``, with ``"list": True`` for a
    list. Attribute values are always strings. ``"*"`` is an error, since
    there is no header to expand it from.

    The constructor takes no catch-all. To gather undeclared keys into the
    ``attributes_other`` column, use ``with_attributes(..., undeclared=...)``.

    To find out which keys a file uses, use :meth:`discover_attributes`.
    ``attributes=True``, or :meth:`with_attributes` with no arguments,
    discovers the keys and declares them::

        gtf = GtfFile("genes.gtf.gz", attributes=True)
        gtf = GtfFile("genes.gtf.gz").with_attributes()

    :meth:`metadata` gives ``"header"`` with one key, ``directives``:
    the directive lines before the first feature, as a list of strings.
    With an index, ``"index"`` holds ``unplaced``, the number of
    unplaced records that the index counts, and the fields of its tabix
    header: ``format``, ``zero_based``, ``chrom_column``,
    ``start_column``, ``end_column``, ``comment_prefix`` and
    ``skip_lines``.
    """

    _format = "gtf"
