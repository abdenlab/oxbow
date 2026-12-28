"""oxbow: the file format bridge to Arrow for genomics.

oxbow reads genomic file formats into Arrow tables, from local files, URLs and object stores. It can
read a region of a file, through the index when the file has one.

Data sources, one class per format:

* Alignments: :class:`SamFile`, :class:`BamFile` and :class:`CramFile`.
* Variant calls: :class:`VcfFile` and :class:`BcfFile`.
* Intervals: :class:`BedFile`, and :class:`IntervalFile` for any other
  delimited text file of intervals.
* Feature annotations: :class:`GffFile` and :class:`GtfFile`.
* Signal and intervals with aggregations: :class:`BigWigFile` and
  :class:`BigBedFile`, and :class:`BbiZoom` for one of their zoom levels.
* Sequences: :class:`FastaFile` and :class:`FastqFile`.

Every data source is a :class:`DataSource`. It declares what it reads with
``with_regions()`` and how a read is split with ``with_partitions()``. It
reads with ``scan()`` and ``read()``, gives one partition with
``partition(i)``, and converts with ``to_pandas()``, ``to_polars()``,
``to_dask()``, ``to_duckdb()`` and ``to_datafusion()``.

Regions: :func:`union` makes one region (:class:`Region`) from many
intervals, :func:`unplaced` declares an alignment file's unplaced records
(:class:`Unplaced`), and :class:`Partition` is one piece
of a plan, for one worker. :func:`discover` asks a constructor or a
``with_*`` method to discover a declaration (:class:`Discover`).
``Region`` is a type only: make one with :func:`union`.

The kernel, which aggregates any Arrow input over a grid: a
:class:`Grid`, made by :func:`grid` or :func:`disjoin`, gives the bins
and the shape of the result of :func:`rasterize`, :func:`resample` and
:func:`resample_summaries`. :func:`slice` gives per-base values for each
zone of a table, and :func:`merge` joins a result's adjacent equal bins
into runs. :func:`events`, :func:`filter` and
:func:`with_column` prepare their input. ``filter`` and ``slice`` are
not in ``__all__``, so ``from oxbow import *`` does not shadow the
builtins of those names; call them as ``ox.filter`` and ``ox.slice``.

Byte sources: :mod:`oxbow.io` holds the adapters that data sources read
their files through, for tuning how a file is read, or reading it through
a function or an obstore store.
"""

from typing import TYPE_CHECKING

from . import _deprecated, io
from ._base import DataSource, Discover, discover
from ._core import __version__
from ._grid import Grid, disjoin, grid
from ._regions import (
    Partition,
    Region,
    Unplaced,
    union,
    unplaced,
)
from .alignment import BamFile, CramFile, SamFile
from .bbi import BbiZoom, BigBedFile, BigWigFile
from .gxf import GffFile, GtfFile
from .interval import BedFile, IntervalFile
from .kernel import (
    events,
    merge,
    rasterize,
    resample,
    resample_summaries,
    with_column,
)
from .kernel import filter as filter
from .kernel import slice as slice
from .sequence import FastaFile, FastqFile
from .variant import BcfFile, VcfFile

# Grouped by data type, as in the module's docstring. ``filter`` and
# ``slice`` are left out, so that ``from oxbow import *`` does not shadow
# the builtins of those names; use them as ``ox.filter`` and ``ox.slice``.
__all__ = [  # noqa: RUF022
    "DataSource",
    "discover",
    "Discover",
    "BamFile",
    "SamFile",
    "CramFile",
    "VcfFile",
    "BcfFile",
    "BedFile",
    "GffFile",
    "GtfFile",
    "IntervalFile",
    "BigWigFile",
    "BigBedFile",
    "BbiZoom",
    "FastaFile",
    "FastqFile",
    "Grid",
    "grid",
    "disjoin",
    "merge",
    "rasterize",
    "resample",
    "resample_summaries",
    "events",
    "with_column",
    "io",
    "union",
    "unplaced",
    "Unplaced",
    "Region",
    "Partition",
    "__version__",
]

if not TYPE_CHECKING:

    def __getattr__(name):
        # The functions of oxbow 0.8: see _deprecated.
        if name in _deprecated.REPLACED:
            return _deprecated.function(name)
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
