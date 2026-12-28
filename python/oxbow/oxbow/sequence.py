"""FASTA and FASTQ data sources, with FASTA slices by region."""

from __future__ import annotations

import json
from typing import TYPE_CHECKING, Literal, SupportsIndex, cast

import pyarrow as pa

from . import _core
from . import io as _io
from ._base import DataSource, _count, _reader
from ._grid import _as_table
from ._regions import Region
from ._types import Interval, TableLike
from .io import SourceLike

if TYPE_CHECKING:
    from ._core import FastaTable, FastqTable


class FastaFile(DataSource):
    """A FASTA file data source.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.

        It can be uncompressed, gzip or bgzip. The compression is detected
        automatically.
    index : str, os.PathLike, bytes, file-like or oxbow.io.Source, or False, optional
        The FASTA index (``.fai``). By default, the index is looked for beside
        the file, as ``<source>.fai``. Pass ``False`` to skip the lookup.
    gzi : str, os.PathLike, bytes, file-like or oxbow.io.Source, or False, optional
        The bgzip index (``.gzi``), written by ``samtools faidx`` for a bgzip
        FASTA. By default, it is looked for beside the file, as
        ``<source>.gzi``. Pass ``False`` to skip the lookup. Giving a
        ``.gzi`` for a file that is not bgzip, or that has no ``.fai``, is an
        error.
    quality_scores : bool, optional [default: False]
        Whether to include a ``quality_scores`` column, all null, so that
        FASTA records have the same columns as FASTQ records.
    batch_size : int, optional [default: 1]
        The number of records in each Arrow record batch when a read does
        not give one. A FASTA record can be a whole chromosome, so the
        default is one. It cannot be changed later.

    Notes
    -----
    A FASTA file is read in two ways. :meth:`scan` and :meth:`read` give
    its records, one row per sequence, from start to end. They do not take
    a region. :meth:`sequence` gives the bases of one region as a string,
    and :meth:`slices` those of many regions as a table. Both need the
    ``.fai`` index. A bgzip file also needs its ``.gzi``, and a plain gzip
    file cannot be sliced. :attr:`has_index` says whether an index is in
    use.

    A slice that runs past either end of its contig is padded with ``N``
    there, so its sequence always has the requested length.

    :meth:`metadata` has no ``"header"`` entry. With the ``.fai`` index,
    ``"index"`` holds one entry for each sequence, by name, with the
    keys ``length``, ``offset``, ``line_bases`` and ``line_width`` of
    its ``.fai`` row.

    Examples
    --------
    ::

        fa = FastaFile("ref.fa")
        fa.sequence("chr1:10,001-10,100")
        fa.slices(zones).read_all()
    """

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: FastaTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    _format = "fasta"

    def __init__(
        self,
        source: SourceLike,
        index: SourceLike | Literal[False] | None = None,
        *,
        gzi: SourceLike | Literal[False] | None = None,
        quality_scores: bool = False,
        batch_size: SupportsIndex = 1,
    ) -> None:
        super().__init__(_io.as_source(source), batch_size)
        self._options = {"quality_scores": bool(quality_scores)}
        # The .gzi is read only for a bgzipped FASTA with its .fai; the core
        # refuses to slice a bgzipped one without it.
        self._open({"fai": index, "gzi": gzi})
        self._gzi = self._companions.get("gzi")
        if gzi is not None and gzi is not False and self._gzi is None:
            raise ValueError(
                f"{self._source.describe()}: a .gzi was given, but a .gzi is read only for a bgzipped FASTA with its .fai"
            )

    def _engine_args(self) -> dict:
        # The query engine's table is the records, whose batches
        # are not this class's one-slice batches.
        return {"kind": "fasta", "options": json.dumps(self._options), "gzi": self._gzi}

    def _no_regions_reason(self) -> str:
        return (
            "its records are whole sequences; read part of one with "
            "sequence() or slices()"
        )

    def _index_metadata(self) -> dict | None:
        """The rows of the ``.fai`` index, by sequence name, as dicts with
        ``length``, ``offset``, ``line_bases`` and ``line_width``."""
        if not self.has_index:
            return None
        return {
            r["name"]: {k: v for k, v in r.items() if k != "name"}
            for r in self._core.records()
        }

    def _sliceable(self, call, *args):
        """`call(*args)`, with the core's "this FASTA cannot be sliced"
        error naming the file, which matters most for a CRAM's reference."""
        try:
            return call(*args)
        except ValueError as e:
            msg = str(e)
            if not msg.startswith("this FASTA "):
                raise
            msg = msg.removeprefix("this FASTA").replace("pass it as gzi", "pass gzi=")
            raise ValueError(f"{self._source.describe()}{msg}") from None

    def _need_index(self, method: str) -> None:
        """Raise ValueError, naming ``method``, if no .fai index is in use."""
        if not self.has_index:
            raise ValueError(
                f"{self._source.describe()} has no .fai index in use, which "
                f"{method}() needs"
            )

    def slices(
        self,
        zones: TableLike,
        *,
        orient: str | None = None,
        zones_per_batch: SupportsIndex | None = None,
    ) -> pa.RecordBatchReader:
        """The sequences of many regions, given as a table of zones.

        Parameters
        ----------
        zones : table-like
            A table with ``chrom``, ``start`` and ``end`` columns, 0-based and
            half-open: a pyarrow table, or anything ``pyarrow.table()``
            accepts, such as a dict of lists or a data frame. A zone is read
            as given: past either end of its contig, its bases are ``N``.
        orient : str, optional
            The name of a strand column of ``zones``. A zone whose strand is
            ``"-"`` gives its reverse complement, and the output has a
            ``reversed`` column. Without ``orient``, every zone is read on
            the ``+`` strand. On a ``"-"`` zone that runs past the contig's
            end, the padding comes first. A strand is ``"+"``, ``"-"``,
            ``"?"``, ``"."`` or null; the last three read as ``+``.
        zones_per_batch : int, optional [default: 4096]
            The number of zones read in each step, so each batch has at most
            this many rows. It is not named ``batch_size``, which counts the
            rows of a read everywhere else.

        Returns
        -------
        pyarrow.RecordBatchReader
            One row per zone, in the order of ``zones``, with ``chrom``,
            ``start``, ``end``, ``reversed`` when ``orient`` is given, and
            ``sequence`` as a string, as :func:`oxbow.slice` gives a
            signal's. Call ``read_all()`` on it for one table.

        Raises
        ------
        ValueError
            If the file has no ``.fai`` index in use. If the file is
            bgzipped and its ``.gzi`` index is not found. If the file is
            compressed with plain gzip, which can only be read whole. If
            ``zones`` lacks ``chrom``, ``start`` or ``end``, or a column that
            ``orient`` names. If its ``start`` is labeled 1-based. If a zone
            is not valid, or names a contig the file does not have. If
            ``zones_per_batch`` is less than 1.
        TypeError
            If ``zones`` cannot be read as a table. If ``zones_per_batch`` is
            not an int, or is a bool.
        """
        self._need_index("slices")
        group = (
            4096
            if zones_per_batch is None
            else _count(zones_per_batch, "zones_per_batch", 1)
        )
        z = _as_table(zones)
        options: dict = {}
        if orient is not None:
            options["orient"] = orient
        reader = self._sliceable(
            self._core.slice_batch,
            z,
            json.dumps(options),
            self._source.read_ranges,
            # The core reads the scan's batch_size as zones per step.
            self._scan_options(group),
        )
        return _reader(reader)

    def sequence(
        self,
        region: str | Interval | Region,
        *,
        strand: Literal["+", "-"] = "+",
    ) -> str:
        """The sequence of one region, as a string.

        Parameters
        ----------
        region : str, tuple or Region
            One region, as a single argument. A string is
            ``"chr1:10,001-10,100"``, 1-based and closed as samtools reads
            it, ``"chr1:10,001"`` to run to the end of the contig, or
            ``"chr1"`` for the whole contig. A tuple is ``(chrom, start,
            end)``, 0-based and half-open, where ``end`` can be None for the
            end of the contig. A contig name that contains ``:`` must be
            given as a tuple. A :class:`oxbow.Region` must hold one
            interval.
        strand : {"+", "-"}, optional [default: "+"]
            The strand to read. ``"-"`` gives the reverse complement.

        Returns
        -------
        str
            The bases. Past either end of the contig, they are ``N``; on the
            ``"-"`` strand, the padding past the end comes first.

        Raises
        ------
        ValueError
            If the region is not valid, names a contig the file does not
            have, or is a Region that does not hold one interval. If
            ``strand`` has an unknown value. If the file has no ``.fai``
            index in use. If the file is bgzipped and its ``.gzi`` index is
            not found. If the file is compressed with plain gzip, which can
            only be read whole.
        TypeError
            If the region is of none of these forms.

        Notes
        -----
        For many regions, or for the coordinates beside the bases, use
        :meth:`slices`.
        """
        self._need_index("sequence")
        if isinstance(region, Region):
            if len(region._intervals) != 1:
                raise ValueError("a Region passed to sequence must hold one interval")
            chrom, start, end = region._intervals[0]
        elif isinstance(region, (str, tuple)):
            chrom, start, end = _core.region(region)
        else:
            raise TypeError(
                f"sequence takes one region: a string, a (chrom, start, end) "
                f"tuple or a Region, not {type(region).__name__}"
            )
        reader = self._sliceable(
            self._core.slice,
            chrom,
            start,
            end,
            json.dumps({"strand": strand}),
            self._source.read_ranges,
            self._scan_options(None),
        )
        t = _reader(reader).read_all()
        # One row, never null: a slice is padded, not dropped.
        return cast("str", t.column("sequence")[0].as_py())


class FastqFile(DataSource):
    """A FASTQ file data source.

    Parameters
    ----------
    source : str, os.PathLike, bytes, file-like, or oxbow.io.Source
        A local path, a URL, a binary file object, a file's bytes, or an
        adapter from :mod:`oxbow.io`, such as :class:`oxbow.io.Opener` for a
        function that opens the file.

        It can be uncompressed, gzip or bgzip. The compression is detected
        automatically.
    quality_scores : bool, optional [default: True]
        Whether to include the ``quality_scores`` column, a list of Phred
        scores per record, decoded from the quality line.
    quality_offset : int, optional [default: 33]
        The offset subtracted from each quality character to give its Phred
        score: 33 for current files, or 64 for old Illumina files.
    batch_size : int, optional [default: 4096]
        The number of rows in each Arrow record batch when a read does not
        give one. It cannot be changed later.

    Notes
    -----
    A FASTQ file has no index, so it is read from start to end:
    :meth:`scan` and :meth:`read` do not take a region. Records whose
    sequence or quality spans more than one line are an error.

    :meth:`metadata` gives an empty dict, since a FASTQ file has no
    header and no index.
    """

    if TYPE_CHECKING:
        # _make sets it from Opened.table, which gives this format's class.
        _core: FastqTable  # pyright: ignore[reportIncompatibleVariableOverride] -- narrows the base's union

    _format = "fastq"

    def __init__(
        self,
        source: SourceLike,
        *,
        quality_scores: bool = True,
        quality_offset: SupportsIndex = 33,
        batch_size: SupportsIndex = 4096,
    ) -> None:
        super().__init__(_io.as_source(source), batch_size)
        self._options = {
            "quality_scores": bool(quality_scores),
            "quality_offset": int(quality_offset),
        }
        self._open()
