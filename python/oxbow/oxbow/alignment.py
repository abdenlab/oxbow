"""SAM, BAM and CRAM data sources."""

from __future__ import annotations

import json
from collections.abc import Iterator, Sequence
from typing import TYPE_CHECKING, Any, Literal, Never, Self, SupportsIndex, cast

import pyarrow as pa

from . import _core
from . import io as _io
from ._base import (
    DataSource,
    Discover,
    FieldDecl,
    _count,
    _no_region,
    _reader,
    _selection,
)
from ._regions import Region, RegionDecl, Unplaced
from ._types import NameArray, Selection
from .io import SourceLike
from .sequence import FastaFile

if TYPE_CHECKING:
    from ._core import BamTable, CramTable, SamTable

TagDecl = bool | Sequence[tuple[str, str] | FieldDecl] | Discover
"""A tag declaration: ``True``, ``False``, :func:`oxbow.discover`, or a
sequence of ``(name, SAM type code)`` pairs and :class:`oxbow.typing.FieldDecl`
dicts. A bare string is not one."""


class _AlignmentFile(DataSource):
    """What the SAM, BAM and CRAM data sources share: the tag declaration,
    the SAM header, and tag discovery."""

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: BamTable | SamTable | CramTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    def __init__(
        self,
        source: SourceLike,
        index: SourceLike | Literal[False] | None = None,
        *,
        tags: TagDecl = False,
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ):
        super().__init__(_io.as_source(source), batch_size)
        self._options = {
            "tags": _selection("tags", tags),
            "tags_other": False,
            "coords": coords,
        }
        self._open({"index": index})

    @property
    def unplaced(self) -> int | None:
        """The number of unplaced reads that the index counts.

        It is None without an index, or when the index does not count them.
        A CRAI never does.
        """
        return self._core.unplaced()

    @property
    def header(self) -> str:
        """The SAM header text as the file holds it."""
        return self._core.header_text()

    def _header_metadata(self) -> dict[str, Any]:
        """The header parsed: ``HD`` as a dict, ``SQ``, ``RG`` and ``PG`` as
        lists of dicts (``LN`` as an int), ``CO`` as a list of strings, as
        the core parses them."""
        return self._core.header()

    @property
    def tags(self) -> list[FieldDecl] | Literal[False]:
        """The tags read into the ``tags`` struct, in its order.

        It is ``False`` when the column is left out.

        Each tag is a declaration in the common form, ``{"name": ...,
        "type": ..., "list": ...}``, with ``type`` one of ``"string"``,
        ``"int"``, ``"float"`` and ``"bytes"``. :meth:`with_tags` accepts
        the list back and makes the same column.
        """
        return self._keys_of("tags", "tags")

    def discover_tags(self, scan_rows: SupportsIndex = 1024) -> list[FieldDecl]:
        """Find the tags that records carry beyond the declared ones.

        Parameters
        ----------
        scan_rows : int, optional [default: 1024]
            The number of records to read. ``-1`` reads the whole file.
            With an index, the first records are those of each contig in
            the order of ``contigs``, then the unplaced records (but not
            for SAM text, whose index does not place them). Without an
            index, they are the first records of the file. The
            declared regions do not limit the records read.

        Returns
        -------
        list of dict
            One declaration per tag, in the common form
            ``{"name": ..., "type": ..., "list": ...}``, typed from each
            tag's SAM type code. Pass it to :meth:`with_tags`.

        Notes
        -----
        A tag seen with more than one type, such as ``XS:i`` from Bowtie2
        and ``XS:A`` from HISAT2, has no single type that holds every
        record. It is left out with a warning, and remains available
        through ``tags_other``.
        """
        return self._discover(scan_rows)

    def with_tags(
        self,
        tags: TagDecl = True,
        *,
        undeclared: Selection = False,
    ) -> Self:
        """The same file with another tag declaration.

        The new declaration replaces the whole tag group. An argument that
        is not given takes its default, not the reader's current value.

        Parameters
        ----------
        tags : bool, sequence, or Discover, optional [default: True]
            The tags to read into typed fields of the ``tags`` struct, in
            the same forms as the ``tags`` argument of the constructor.
            ``True`` discovers the tags in the first 1,024 records, as
            ``ox.discover(1024)`` does. ``False`` leaves the ``tags`` column
            out. ``[]`` gives a ``tags`` struct with no fields.
        undeclared : bool, str, list of str, or dict, optional [default: False]
            Which undeclared tags to gather into the ``tags_other`` column,
            a map from tag name to the tag's value as text. ``True`` or
            ``"*"`` gathers every undeclared tag. A list gathers only the
            tags it names. ``{"exclude": [...]}`` gathers every undeclared
            tag except those. ``False`` leaves the column out.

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

            bam.with_tags()                    # discover, from 1,024 records
            bam.with_tags(ox.discover(-1))     # discover, from the whole file
            bam.with_tags([("NM", "i")])
            bam.with_tags(False, undeclared=True)  # every tag, as text
        """
        self._check_not_partition("with_tags")
        return self._with_options(
            tags=_selection("tags", tags),
            tags_other=_selection("undeclared", undeclared),
        )


class SamFile(_AlignmentFile):
    """A SAM file data source.

    SAM records are read into the same schema as BAM records.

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

        The index is built with the SAM preset (``tabix -p sam``).
    tags : bool, sequence, or Discover, optional [default: False]
        The tags to read into typed fields of the ``tags`` struct. By
        default, the ``tags`` column is left out. ``True`` discovers the
        tags in the first 1,024 records, and ``ox.discover(n)`` in the first
        ``n``. A list declares exactly those tags, in its order; see Notes.
        ``[]`` gives a ``tags`` struct with no fields. ``"*"`` raises
        ``ValueError``, since the header declares no tags.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        SAM text uses the ``"11"`` convention.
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

    The header does not declare the tags that records carry, so tags are
    not typed unless you declare them. Each tag is declared as a
    ``(name, type)`` pair, where the type is a SAM type code: ``"A"``,
    ``"i"``, ``"f"``, ``"Z"``, ``"H"``, or ``"B:<subtype>"`` for an array
    (``"B:C"``, ``"B:f"``). A tag can also be declared in the common form
    ``{"name": "NM", "type": "int"}``. ``"*"`` is an error, since there is
    no header to expand it from.

    The constructor takes no catch-all. To gather undeclared tags into the
    ``tags_other`` column, use ``with_tags(..., undeclared=...)``.

    To find out which tags a file uses, use :meth:`discover_tags`, and
    pass the result to :meth:`with_tags`::

        sam = SamFile("reads.sam.gz")
        sam = sam.with_tags(sam.discover_tags())

    :meth:`metadata` gives the parsed header under ``"header"``, with
    one key for each type of header line: ``HD`` as a dict, ``SQ``,
    ``RG`` and ``PG`` as lists of dicts, and ``CO`` as a list of
    strings. Each key is present when the header has such lines. With an
    index, ``"index"`` holds the fields of its tabix header: ``format``,
    ``zero_based``, ``chrom_column``, ``start_column``, ``end_column``,
    ``comment_prefix`` and ``skip_lines``. The number of unplaced reads
    is :attr:`unplaced`.
    """

    _format = "sam"


class BamFile(_AlignmentFile):
    """A BAM file data source.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.
    index : str, os.PathLike, bytes, file-like or oxbow.io.Source, or False, optional
        The BAI (``.bai``) or CSI (``.csi``) index. By default, the index is
        looked for beside the file, as ``<source>.bai`` or ``<source>.csi``,
        or with the ``.bam`` extension replaced. Pass ``False`` to skip the
        lookup and read the file without an index.
    tags : bool, sequence, or Discover, optional [default: False]
        The tags to read into typed fields of the ``tags`` struct. By
        default, the ``tags`` column is left out. ``True`` discovers the
        tags in the first 1,024 records, and ``ox.discover(n)`` in the first
        ``n``. A list declares exactly those tags, in its order; see Notes.
        ``[]`` gives a ``tags`` struct with no fields. ``"*"`` raises
        ``ValueError``, since the header declares no tags.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        SAM text uses the ``"11"`` convention.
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

    The header does not declare the tags that records carry, so tags are
    not typed unless you declare them. Each tag is declared as a
    ``(name, type)`` pair, where the type is a SAM type code: ``"A"``,
    ``"i"``, ``"f"``, ``"Z"``, ``"H"``, or ``"B:<subtype>"`` for an array
    (``"B:C"``, ``"B:f"``). A tag can also be declared in the common form
    ``{"name": "NM", "type": "int"}``. ``"*"`` is an error, since there is
    no header to expand it from.

    The constructor takes no catch-all. To gather undeclared tags into the
    ``tags_other`` column, use ``with_tags(..., undeclared=...)``.

    To find out which tags a file uses, use :meth:`discover_tags`, and
    pass the result to :meth:`with_tags`::

        bam = BamFile("reads.bam")
        bam = bam.with_tags(bam.discover_tags())

    :meth:`metadata` gives the parsed header under ``"header"``, with
    one key for each type of header line: ``HD`` as a dict, ``SQ``,
    ``RG`` and ``PG`` as lists of dicts, and ``CO`` as a list of
    strings. Each key is present when the header has such lines. There
    is no ``"index"`` entry. The number of unplaced reads that the index
    counts is :attr:`unplaced`.
    """

    _format = "bam"


class CramFile(_AlignmentFile):
    """A CRAM file data source.

    CRAM records are read into the same schema as BAM records.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.
    index : str, os.PathLike, bytes, file-like or oxbow.io.Source, or False, optional
        The CRAI (``.crai``) index. By default, the index is looked for beside
        the file, as ``<source>.crai`` or with the ``.cram`` extension
        replaced. Pass ``False`` to skip the lookup and read the file
        without an index.
    reference : str, os.PathLike, bytes, file-like or oxbow.io.Source, optional
        The FASTA file that the CRAM was written against. It can be
        uncompressed or bgzip. Only the bases that a query needs are read
        from it. It can be omitted for a file that embeds its reference or
        was written without one.
    reference_index : str, os.PathLike, bytes, file-like or oxbow.io.Source, optional
        The reference's FASTA index (``.fai``). By default, it is looked for
        beside the reference, as ``<reference>.fai``.
    reference_gzi : str, os.PathLike, bytes, file-like or oxbow.io.Source, optional
        The reference's bgzip index (``.gzi``), needed only for a bgzip
        reference. By default, it is looked for beside the reference, as
        ``<reference>.gzi``.
    tags : bool, sequence, or Discover, optional [default: False]
        The tags to read into typed fields of the ``tags`` struct. By
        default, the ``tags`` column is left out. ``True`` discovers the
        tags in the first 1,024 records, and ``ox.discover(n)`` in the first
        ``n``. A list declares exactly those tags, in its order; see Notes.
        ``[]`` gives a ``tags`` struct with no fields. ``"*"`` raises
        ``ValueError``, since the header declares no tags.
    coords : {"01", "11"}, optional [default: "01"]
        The coordinate convention of the output. ``"01"`` gives 0-based,
        half-open intervals. ``"11"`` gives 1-based, closed intervals: each
        start is one greater.

        SAM text uses the ``"11"`` convention.
    batch_size : int, optional [default: 4096]
        The number of rows in each Arrow record batch when a read does not
        give one. It cannot be changed later.

    Notes
    -----
    A region is read through the index, which fetches only the parts of
    the file that hold the region. Without the index, :meth:`with_regions`
    raises ``ValueError`` for any region other than :func:`oxbow.unplaced`,
    whose unplaced records are read with or without the index. A CramFile
    makes no partitions, so
    :meth:`with_partitions` and :meth:`partition` raise
    ``NotImplementedError``. :attr:`has_index` says whether an index is in use.

    Without the index, a read of the whole file reads it twice: first its
    container and slice headers, to find which windows of the reference
    the records need, and then the records.

    A slice that needs bases that no reference supplies is an error, and
    the error names the contig.

    Some CRAM records do not read back exactly as the same records in a
    BAM would, and :attr:`decoding` lists the differences:

    * A read whose name the file does not store gets a generated name.
    * ``MD`` and ``NM`` tags appear only when the file stores them. They
      are not recomputed.
    * ``=`` and ``X`` CIGAR operations come back as ``M``.
    * An unmapped read's mapping quality, which CRAM does not store, reads
      as 0, as htslib gives it.

    The header does not declare the tags that records carry, so tags are
    not typed unless you declare them. Each tag is declared as a
    ``(name, type)`` pair, where the type is a SAM type code: ``"A"``,
    ``"i"``, ``"f"``, ``"Z"``, ``"H"``, or ``"B:<subtype>"`` for an array
    (``"B:C"``, ``"B:f"``). A tag can also be declared in the common form
    ``{"name": "NM", "type": "int"}``. ``"*"`` is an error, since there is
    no header to expand it from.

    The constructor takes no catch-all. To gather undeclared tags into the
    ``tags_other`` column, use ``with_tags(..., undeclared=...)``.

    To find out which tags a file uses, use :meth:`discover_tags`, and
    pass the result to :meth:`with_tags`::

        cram = CramFile("reads.cram", reference="ref.fa")
        cram = cram.with_tags(cram.discover_tags())

    :meth:`metadata` gives the parsed header under ``"header"``, with
    one key for each type of header line: ``HD`` as a dict, ``SQ``,
    ``RG`` and ``PG`` as lists of dicts, and ``CO`` as a list of
    strings. Each key is present when the header has such lines. There
    is no ``"index"`` entry.
    """

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: CramTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    _format = "cram"

    def _engine_args(self) -> dict:
        """The engines read a CRAM whose reference is embedded, or that
        needs none, but cannot yet be given an external reference."""
        if self._reference is not None:
            raise NotImplementedError(
                "DataFusion cannot be given a CRAM's reference yet; "
                "read() and to_polars() can, and a CRAM that embeds its "
                "reference reads through the engines without one"
            )
        return super()._engine_args()

    def __init__(
        self,
        source: SourceLike,
        index: SourceLike | Literal[False] | None = None,
        *,
        reference: SourceLike | None = None,
        reference_index: SourceLike | Literal[False] | None = None,
        reference_gzi: SourceLike | Literal[False] | None = None,
        tags: TagDecl = False,
        coords: Literal["01", "11"] = "01",
        batch_size: SupportsIndex = 4096,
    ):
        # Set before the file is opened: discovery in the constructor
        # scans, and a CRAM scan needs the reference.
        self._reference = (
            FastaFile(reference, reference_index, gzi=reference_gzi)
            if reference is not None
            else None
        )
        self._windows: list[tuple[str, int, int]] | None = None
        super().__init__(
            source,
            index,
            tags=tags,
            coords=coords,
            batch_size=batch_size,
        )

    @property
    def decoding(self) -> dict[str, str | int]:
        """What this decoder gives that a BAM read would not.

        The keys are fixed: ``decoder`` (name and version), ``names``
        (``"generated"``), ``md_nm`` (``"as stored"``), ``cigar`` (``"M"``:
        ``=`` and ``X`` come back as ``M``) and ``unmapped_mapping_quality``
        (``0``).
        """
        return _core.cram_decoding()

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
            The batches, as :meth:`DataSource.scan` gives them. See Notes
            for what differs in CRAM.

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
            If the source or the reference fails while the records are
            read.

        Notes
        -----
        A partition is not supported yet.

        A region is read one contig at a time, in the file's order of
        contigs, with the reference of the slices that hold that contig's
        intervals. Each slice is decoded once, however many of the
        intervals it holds. With an index, a whole-file read also goes
        contig by contig and then reads the unplaced records. ``limit``
        counts across all of them.

        The reference is fetched one contig at a time, as the batches are
        read. ``scan()`` itself fetches no reference.
        """
        _no_region(args, "scan")
        limit = None if limit is None else _count(limit, "limit", 0)
        if self._partition is not None:
            raise NotImplementedError("CRAM does not read a partition yet")
        pieces = self._pieces()
        # A scan of no records checks the columns and options at the call
        # and gives the scan's schema. It fetches no reference and reads no
        # records.
        empty = self._scan_one(pieces[0] if pieces else "*", columns, batch_size, 0)
        if not pieces or limit == 0:
            return empty

        def batches() -> Iterator[pa.RecordBatch]:
            left = limit
            for piece in pieces:
                if left == 0:
                    return
                for batch in self._scan_one(piece, columns, batch_size, left):
                    if left is not None:
                        left -= batch.num_rows
                    yield batch

        return pa.RecordBatchReader.from_batches(empty.schema, batches())

    def with_regions(self, regions: RegionDecl) -> Self:
        new = super().with_regions(regions)
        # A declaration CRAM cannot read raises here, not at the read.
        if not new.has_index and isinstance(new.regions, Region):
            raise ValueError(
                f"{self._source.describe()} has no CRAM index (.crai) in use, "
                "and a CRAM file reads a region only through its index; read "
                "the file whole, or open it with its index"
            )
        return new

    with_regions.__doc__ = _AlignmentFile.with_regions.__doc__

    def _pieces(self) -> list:
        """The core queries, as JSON values, that a scan reads one after
        another: None for the whole file without an index; else a
        ``{"union": ...}`` for each contig and ``"*"`` for the unplaced
        records; or one ``{"union": ...}`` for each contig of the declared
        region, in the file's order of contigs. An interval's end is None
        for the end of the contig."""
        r = self.regions
        if r is None and not self.has_index:
            return [None]
        if r is None:
            return [{"union": [[name, 0, length]]} for name, length in self.contigs] + [
                "*"
            ]
        if isinstance(r, Unplaced):
            return ["*"]
        by_contig: dict[str, list] = {}
        for chrom, start, end in r._intervals:
            by_contig.setdefault(chrom, []).append([chrom, start, end])
        # The header's contigs first, in its order; a contig it lacks comes
        # after, so that the core's error names it at the read.
        order = [name for name, _ in self.contigs if name in by_contig]
        order += [c for c in by_contig if c not in order]
        return [{"union": by_contig[c]} for c in order]

    _no_partitions = (
        "each partition would need its own window of the reference, which "
        "the planner does not give yet"
    )

    def _lacks_index(self) -> bool:
        # CRAM reads regions only through its index, and refuses them
        # without one, so there is nothing to warn about.
        return False

    def _scan_one(
        self,
        piece,
        columns,
        batch_size: SupportsIndex | None,
        limit: SupportsIndex | None = None,
    ) -> pa.RecordBatchReader:
        region_json = json.dumps(piece)
        reference = (
            [] if limit == 0 else self._fetch(self._core.reference_windows(region_json))
        )
        reader = self._core.scan(
            region_json,
            self._source.read_ranges,
            self._scan_options(batch_size, columns, limit),
            reference,
        )
        return _reader(reader)

    def _file_windows(self) -> list[tuple[str, int, int]]:
        """The windows of the whole file, from its headers (no index); kept,
        since they do not change."""
        if self._windows is None:
            reader = self._core.scan_file_windows(
                self._source.read_ranges, self._scan_options(None)
            )
            t = _reader(reader).read_all()
            # The core's windows have no nulls; pyarrow-stubs give the
            # values as Any | None.
            self._windows = list(
                zip(
                    cast("list[str]", t.column("contig").to_pylist()),
                    cast("list[int]", t.column("start").to_pylist()),
                    cast("list[int]", t.column("end").to_pylist()),
                )
            )
        return self._windows

    def _fetch(
        self, windows: list[tuple[str, int, int]] | None
    ) -> list[tuple[str, int, bytes]]:
        """The bases of `windows` from the reference; without an index, of the
        windows the file's headers give."""
        if self._reference is None:
            return []
        if windows is None:
            windows = self._file_windows()
        if not windows:
            return []
        if not self._reference.has_index:
            # Checked here, so the message names the reference and its
            # argument rather than FastaFile.slices, which the user never
            # called.
            raise ValueError(
                f"the reference {self._reference._source.describe()} has no "
                ".fai index in use, which a CRAM read needs; give the .fai as "
                "reference_index="
            )
        # One batch of slices, so the windows' byte ranges are fetched
        # together and merged rather than one request per window.
        zones = pa.table(
            {
                "chrom": [w[0] for w in windows],
                "start": [w[1] for w in windows],
                "end": [w[2] for w in windows],
            }
        )
        # A slice past its contig is padded with N, which a decoder must not
        # read as bases: a window past the reference's contig means the
        # reference is not the CRAM's, so it is refused here. The core checks
        # no MD5.
        lengths = dict(self._reference.contigs)
        for chrom, start, end in windows:
            n = lengths.get(chrom)
            if n is not None and (start < 0 or end > n):
                raise ValueError(
                    f"the reference {self._reference._source.describe()}: "
                    f"window {chrom}:{start}-{end} is outside the contig of "
                    f"length {n}"
                )
        sequences = cast(
            "list[str]",
            self._reference.slices(zones, zones_per_batch=len(windows))
            .read_all()
            .column("sequence")
            .to_pylist(),
        )
        return [
            (name, start, seq.encode())
            for (name, start, _), seq in zip(windows, sequences)
        ]
