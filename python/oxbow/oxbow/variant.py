"""VCF and BCF data sources."""

from __future__ import annotations

from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
    NotRequired,
    Self,
    SupportsIndex,
    TypeAlias,
    TypedDict,
)

from . import io as _io
from ._base import DataSource, Discover, FieldDecl, _selection
from ._types import Exclude, NameArray, Selection
from .io import SourceLike

if TYPE_CHECKING:
    from ._core import BcfTable, VcfTable

# A header definition, (ID, Number, Type), as header_info_defs gives it;
# Number and Type can be None.
_VcfDef: TypeAlias = tuple[str, str | None, str | None]


# A key in the header's terms, as a dict: {"key": "XX", "number": "A",
# "type": "Float"}; number is "1" when it is left out. The functional form
# keeps NotRequired a real object under "from __future__ import annotations".
_VcfKeyDecl = TypedDict(
    "_VcfKeyDecl", {"key": str, "number": NotRequired[str], "type": str}
)


# One key: a name, a header definition or a declaration dict.
_VcfEntry: TypeAlias = str | _VcfDef | FieldDecl | _VcfKeyDecl
# A list or a tuple, not a Sequence, since a bare str is a Sequence[str] and
# is refused at runtime. A list is invariant, so the lists of one kind of
# entry are listed beside the mixed one, and a NumPy array of names is
# taken as a list.
Fields: TypeAlias = (
    bool
    | Literal["*"]
    | Exclude
    | list[str]
    | list[_VcfDef]
    | list[FieldDecl]
    | list[_VcfKeyDecl]
    | list[_VcfEntry]
    | tuple[_VcfEntry, ...]
    | NameArray
)
Layout = Literal["field", "sample", "field_struct", "sample_struct"]


class _VariantCallFile(DataSource):
    """What the VCF and BCF data sources share: the INFO and genotype
    declarations, the VCF header, and INFO discovery."""

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: VcfTable | BcfTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    def __init__(
        self,
        source: SourceLike,
        index: SourceLike | Literal[False] | None = None,
        *,
        info_fields: Fields | Discover = False,
        samples: Selection = False,
        genotype_fields: Fields = True,
        genotype_layout: Layout = "field",
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ):
        super().__init__(_io.as_source(source), batch_size)
        self._options = {
            "info_fields": _selection("info_fields", info_fields),
            "info_other": False,
            "samples": _selection("samples", samples),
            "genotype_fields": _selection("genotype_fields", genotype_fields),
            "format_other": False,
            "genotype_layout": genotype_layout,
            "coords": coords,
        }
        self._open({"index": index})

    @property
    def header(self) -> str:
        """The VCF header text, through the ``#CHROM`` line.

        For a BCF, this is the header text that the file embeds.
        """
        return self._core.header_text()

    def _header_metadata(self) -> dict[str, Any]:
        """The header parsed: ``fileformat``; ``contigs``, ``infos``,
        ``formats``, ``filters`` and ``alts`` as dicts by ID; ``samples``;
        and ``other`` for the remaining ``##`` lines, as the core parses
        them."""
        return self._core.header()

    @property
    def header_info_defs(self) -> list[tuple[str, str | None, str | None]]:
        """Every INFO key the header declares, as ``(key, Number, Type)``.

        The keys are in header order. ``with_info_fields`` accepts this list
        as it is. The full definitions, with ``Description``, are in
        ``metadata()["header"]["infos"]``.
        """
        return [
            (k, d.get("Number"), d.get("Type"))
            for k, d in self._header_metadata()["infos"].items()
        ]

    @property
    def header_format_defs(self) -> list[tuple[str, str | None, str | None]]:
        """Every FORMAT (genotype) key the header declares.

        Each key is a ``(key, Number, Type)`` tuple, in header order.
        ``with_samples`` accepts this list as ``genotype_fields``. The full
        definitions are in ``metadata()["header"]["formats"]``.
        """
        return [
            (k, d.get("Number"), d.get("Type"))
            for k, d in self._header_metadata()["formats"].items()
        ]

    @property
    def header_samples(self) -> list[str]:
        """All samples as given in the header, in order."""
        return self._core.all_samples()

    @property
    def info_fields(self) -> list[FieldDecl] | Literal[False]:
        """The INFO keys that are read, in the order of the ``info`` struct.

        It is ``False`` when the ``info`` column is left out.

        Each key is a declaration in the common form, ``{"name": ...,
        "type": ..., "list": ...}``, with ``type`` one of ``"string"``,
        ``"int"``, ``"float"`` and ``"bool"`` (a Flag). The keys are those
        selected by the ``info_fields`` argument, in the order of the list
        given, or in header order for ``"*"`` and ``{"exclude": [...]}``.

        The declarations can be changed and passed back through
        :meth:`with_info_fields`. For example, setting ``"list"`` to True
        reads a ``Number=1`` key as a list of one value. For the header's
        own declarations, see ``metadata()["header"]["infos"]``.
        """
        if self._options["info_fields"] is False:
            return False
        return self._core.info_fields()

    @property
    def genotype_fields(self) -> list[FieldDecl] | Literal[False]:
        """The FORMAT keys that are read for each sample, in output order.

        In the common form, chosen as for :attr:`info_fields`. ``False``
        when ``genotype_fields`` is ``False``. While ``samples`` is
        ``False``, no genotypes are read, and this is the declaration that
        a sample selection would read, so :meth:`with_samples` accepts it
        back. For the header's own declarations, see
        ``metadata()["header"]["formats"]``.
        """
        if self._options["genotype_fields"] is False:
            return False
        if self._options["samples"] is False:
            # The core resolves the FORMAT keys only for a genotypes
            # column; with no samples, that column has no rows to cost.
            return self._with_options(samples=[]).genotype_fields
        return self._core.genotype_fields()

    @property
    def samples(self) -> list[str] | Literal[False]:
        """The ``samples`` declaration.

        It is the names of the samples whose genotypes are read, in declared
        order, or ``False`` when no genotype column is read. ``"*"`` gives
        every name that the header lists. ``with_samples`` accepts this
        value back. The header's own list is :attr:`header_samples`.
        """
        if self._options["samples"] is False:
            return False
        return self._core.samples()

    def with_info_fields(
        self,
        info_fields: Fields | Discover = True,
        *,
        undeclared: Selection = False,
    ) -> Self:
        """The same file with another INFO declaration.

        The new declaration replaces the whole INFO group. An argument that
        is not given takes its default, not the reader's current value.

        Parameters
        ----------
        info_fields : bool, str, sequence, dict, or Discover, optional [default: True]
            The INFO keys to read into typed fields, in the same forms as
            the ``info_fields`` argument of the constructor. ``True``, the
            default, reads every key the header declares. ``False`` leaves
            the ``info`` column out. ``[]`` gives an ``info`` struct with no
            fields.
        undeclared : bool, str, list of str, or dict, optional [default: False]
            Which INFO keys not read into ``info`` to gather into the
            ``info_other`` column, a map from key to the value as text.
            ``True`` or ``"*"`` gathers every such key. A list gathers only
            the keys it names. ``{"exclude": [...]}`` gathers every such key
            except those. ``False`` leaves the column out.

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

            vcf.with_info_fields()                 # every key the header declares
            vcf.with_info_fields(ox.discover())    # and the undeclared keys in 1,024 records
            vcf.with_info_fields(["DP", ("AF", "A", "Float")])
        """
        self._check_not_partition("with_info_fields")
        return self._with_options(
            info_fields=_selection("info_fields", info_fields),
            info_other=_selection("undeclared", undeclared),
        )

    def discover_info_fields(self, scan_rows: SupportsIndex = 1024) -> list[FieldDecl]:
        """Find and type the INFO keys that the header does not declare.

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
            ``{"name": ..., "type": ..., "list": ...}``. Add them to the
            ``info_fields`` declaration, through :meth:`with_info_fields`.

        Notes
        -----
        A key that is never given a value is typed ``bool``, as a VCF Flag.
        Any other key gets the narrowest of ``int`` (32 bits), ``float`` and
        ``string`` that can hold every value seen, and is a list when some
        value holds a comma.

        The keys are found against the header's declarations, whatever the
        reader declares, so a key the header declares is never returned.
        """
        return self._with_options(info_fields="*")._discover(scan_rows)

    def with_samples(
        self,
        samples: Selection = True,
        *,
        genotype_fields: Fields = True,
        genotype_layout: Layout = "field",
        undeclared: Selection = False,
    ) -> Self:
        """The same file with another genotype declaration.

        The new declaration replaces the whole genotype group: the samples,
        the FORMAT keys, the layout and the catch-all. An argument that is
        not given takes its default, not the reader's current value.

        Parameters
        ----------
        samples : bool, str, list of str, or dict, optional [default: True]
            The samples whose genotypes are read, in the same forms as the
            ``samples`` argument of the constructor. ``True``, the default,
            reads every sample. ``False`` leaves the genotypes out.
        genotype_fields : bool, str, sequence, or dict, optional [default: True]
            The FORMAT keys to read for each sample, in the same forms as the
            ``genotype_fields`` argument of the constructor. ``True`` reads
            every key the header declares. ``False`` leaves the genotypes
            out.
        genotype_layout : {"field", "sample", "field_struct", "sample_struct"}, optional [default: "field"]
            How the genotypes are laid out, as for the ``genotype_layout``
            argument of the constructor.
        undeclared : bool, str, list of str, or dict, optional [default: False]
            Which FORMAT keys not read into typed fields to gather into an
            ``other`` field of the genotypes, a map from key to the value
            as text, in the same forms as for :meth:`with_info_fields`.

        Returns
        -------
        same type as self
            A new data source over the same file. It shares the parsed
            index, so the only cost is parsing the header again.

        Raises
        ------
        ValueError
            If this data source is one partition of another.
        """
        self._check_not_partition("with_samples")
        return self._with_options(
            samples=_selection("samples", samples),
            genotype_fields=_selection("genotype_fields", genotype_fields),
            genotype_layout=genotype_layout,
            format_other=_selection("undeclared", undeclared),
        )


class VcfFile(_VariantCallFile):
    """A VCF file data source.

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
    info_fields : bool, str, sequence, dict, or Discover, optional [default: False]
        The INFO keys to read into typed fields of the ``info`` struct. By
        default, the ``info`` column is left out. ``True`` or ``"*"`` reads
        every key that the header declares. A list names the keys to read;
        see Notes. ``{"exclude": [...]}`` reads every declared key except
        those. ``[]`` gives an ``info`` struct with no fields.
        ``ox.discover(n)`` reads the first ``n`` records, and declares the
        header's keys and the undeclared keys found.
    samples : bool, str, list of str, or dict, optional [default: False]
        The samples whose genotypes are read. By default, the genotypes are
        left out. ``True`` or ``"*"`` reads every sample. A list names the
        samples, and ``{"exclude": [...]}`` reads every sample except those.
        A list gives the samples in its order, and naming a sample twice is
        an error. The other forms give them in header order. ``[]`` keeps
        the genotypes with no samples.
    genotype_fields : bool, str, sequence, or dict, optional [default: True]
        The FORMAT keys to read for each sample, in the same forms as
        ``info_fields``. ``True`` reads every key the header declares.
        ``False`` leaves the genotypes out. It has no effect while
        ``samples`` is ``False``.
    genotype_layout : {"field", "sample", "field_struct", "sample_struct"}, optional [default: "field"]
        How the genotypes are laid out. ``"field"`` gives a ``genotypes``
        column with one list per FORMAT key, holding one value per sample.
        ``"sample"`` gives a ``samples`` column with one struct per sample.
        ``"field_struct"`` and ``"sample_struct"`` give the same columns,
        with one struct field per sample, named by the sample.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        VCF text uses the ``"11"`` convention.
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

    Keys that are not declared are left out. To gather them as text, use
    ``with_info_fields(undeclared=...)`` for INFO keys and
    ``with_samples(..., undeclared=...)`` for FORMAT keys.

    A list in ``info_fields`` or ``genotype_fields`` holds one entry per
    key, in any of these forms:

    * a name, ``"DP"``, for a key that the header declares;
    * a ``(key, number, type)`` triple in the header's terms, such as
      ``("XX", "A", "Float")``, where a number other than ``"0"`` or ``"1"``
      makes a list;
    * the same as a dict, ``{"key": "XX", "number": "A", "type": "Float"}``;
    * the common form, ``{"name": "XX", "type": float, "list": True}``,
      with type ``str``, ``int``, ``float`` or ``bool`` (a Flag), or their
      names.

    A typed entry declares a key that the header does not, or overrides the
    header's declaration of a key. An override can read a ``Number=1`` key
    as a list of one value, or an ``int`` key as ``float``. The properties
    :attr:`info_fields` and :attr:`genotype_fields` give the keys being read
    in the common form, so they can be changed and passed back.

    INFO and genotypes are opt-in: a reader made with no declarations has
    neither column. To add them to an open file, use
    :meth:`with_info_fields` and :meth:`with_samples`. To find INFO keys
    that the header does not declare, use :meth:`discover_info_fields`.
    ``"*"`` cannot be combined with other keys, so to add the result to the
    keys being read, name those keys::

        vcf = VcfFile("calls.vcf.gz", info_fields=True)
        vcf = vcf.with_info_fields(vcf.info_fields + vcf.discover_info_fields())

    :meth:`metadata` gives the parsed header under ``"header"``, with
    the keys ``fileformat``, ``contigs``, ``infos``, ``formats``,
    ``filters``, ``alts``, ``samples`` and ``other``. The values of
    ``contigs``, ``infos``, ``formats``, ``filters`` and ``alts`` are
    dicts by ID, ``samples`` is the list of sample names, and ``other``
    holds the remaining header lines. With an index, ``"index"`` holds
    ``unplaced``, the number of unplaced records that the index counts,
    and the fields of its tabix header: ``format``, ``zero_based``,
    ``chrom_column``, ``start_column``, ``end_column``,
    ``comment_prefix`` and ``skip_lines``.
    """

    _format = "vcf"


class BcfFile(_VariantCallFile):
    """A BCF file data source.

    BCF records are read into the same schema as VCF records.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.

        It can be uncompressed or bgzip. The compression is detected
        automatically.
    index : str, os.PathLike, bytes, file-like or oxbow.io.Source, or False, optional
        The CSI (``.csi``) index. By default, the index is looked for beside
        the file, as ``<source>.csi``. Pass ``False`` to skip the lookup and
        read the file without an index.
    info_fields : bool, str, sequence, dict, or Discover, optional [default: False]
        The INFO keys to read into typed fields of the ``info`` struct. By
        default, the ``info`` column is left out. ``True`` or ``"*"`` reads
        every key that the header declares. A list names the keys to read;
        see Notes. ``{"exclude": [...]}`` reads every declared key except
        those. ``[]`` gives an ``info`` struct with no fields.
        ``ox.discover(n)`` reads the first ``n`` records, and declares the
        header's keys and the undeclared keys found.
    samples : bool, str, list of str, or dict, optional [default: False]
        The samples whose genotypes are read. By default, the genotypes are
        left out. ``True`` or ``"*"`` reads every sample. A list names the
        samples, and ``{"exclude": [...]}`` reads every sample except those.
        A list gives the samples in its order, and naming a sample twice is
        an error. The other forms give them in header order. ``[]`` keeps
        the genotypes with no samples.
    genotype_fields : bool, str, sequence, or dict, optional [default: True]
        The FORMAT keys to read for each sample, in the same forms as
        ``info_fields``. ``True`` reads every key the header declares.
        ``False`` leaves the genotypes out. It has no effect while
        ``samples`` is ``False``.
    genotype_layout : {"field", "sample", "field_struct", "sample_struct"}, optional [default: "field"]
        How the genotypes are laid out. ``"field"`` gives a ``genotypes``
        column with one list per FORMAT key, holding one value per sample.
        ``"sample"`` gives a ``samples`` column with one struct per sample.
        ``"field_struct"`` and ``"sample_struct"`` give the same columns,
        with one struct field per sample, named by the sample.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        VCF text uses the ``"11"`` convention.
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

    Keys that are not declared are left out. To gather them as text, use
    ``with_info_fields(undeclared=...)`` for INFO keys and
    ``with_samples(..., undeclared=...)`` for FORMAT keys.

    A list in ``info_fields`` or ``genotype_fields`` holds one entry per
    key, in any of these forms:

    * a name, ``"DP"``, for a key that the header declares;
    * a ``(key, number, type)`` triple in the header's terms, such as
      ``("XX", "A", "Float")``, where a number other than ``"0"`` or ``"1"``
      makes a list;
    * the same as a dict, ``{"key": "XX", "number": "A", "type": "Float"}``;
    * the common form, ``{"name": "XX", "type": float, "list": True}``,
      with type ``str``, ``int``, ``float`` or ``bool`` (a Flag), or their
      names.

    A typed entry declares a key that the header does not, or overrides the
    header's declaration of a key. An override can read a ``Number=1`` key
    as a list of one value, or an ``int`` key as ``float``. The properties
    :attr:`info_fields` and :attr:`genotype_fields` give the keys being read
    in the common form, so they can be changed and passed back.

    INFO and genotypes are opt-in: a reader made with no declarations has
    neither column. To add them to an open file, use
    :meth:`with_info_fields` and :meth:`with_samples`. To find INFO keys
    that the header does not declare, use :meth:`discover_info_fields`.
    ``"*"`` cannot be combined with other keys, so to add the result to the
    keys being read, name those keys::

        bcf = BcfFile("calls.bcf", info_fields=True)
        bcf = bcf.with_info_fields(bcf.info_fields + bcf.discover_info_fields())

    :meth:`metadata` gives the parsed header under ``"header"``, with
    the keys ``fileformat``, ``contigs``, ``infos``, ``formats``,
    ``filters``, ``alts``, ``samples`` and ``other``. The values of
    ``contigs``, ``infos``, ``formats``, ``filters`` and ``alts`` are
    dicts by ID, ``samples`` is the list of sample names, and ``other``
    holds the remaining header lines. With an index, ``"index"`` holds
    ``unplaced``, the number of unplaced records that the index counts.
    """

    _format = "bcf"
