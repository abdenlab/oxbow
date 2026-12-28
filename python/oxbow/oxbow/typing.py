"""Names for annotating code that uses oxbow, as ``numpy.typing`` does for
NumPy: ``from oxbow.typing import Selection``.

These names are not in the ``oxbow`` namespace. Each is a real object at
runtime, so ``typing.get_type_hints`` resolves annotations in user code
that use them. They are defined in private modules that oxbow's own
modules import at runtime, so ``get_type_hints`` also resolves oxbow's own
signatures, except where one names a type of an optional library, such as
``pandas.DataFrame``: those types are imported only for type checkers, and
``get_type_hints`` raises ``NameError`` for them unless they are given as
``localns``. ``import oxbow`` does not load this module.
"""

from typing import TypeAlias

# Region, Unplaced and Source are not in __all__. They were
# attributes of this module before the aliases moved out of it, and stay;
# the redundant "as" tells pyright, in strict mode, that each is a
# re-export and not an unused import. The aliases imported with a leading
# underscore are given again below, under their public names, with their
# documentation.
from ._regions import Region as Region  # noqa: PLC0414 -- a re-export, see above
from ._regions import RegionDecl as _RegionDecl
from ._regions import RegionLike as _RegionLike
from ._regions import Unplaced as Unplaced  # noqa: PLC0414 -- a re-export, see above
from ._types import (
    ArrowStreamExportable,
    Contigs,
    Exclude,
    FieldDecl,
    SeekableReader,
    SourceKnobs,
)
from ._types import Interval as _Interval
from ._types import Selection as _Selection
from ._types import TableLike as _TableLike
from .io import Source as Source  # noqa: PLC0414 -- a re-export, see above
from .io import SourceLike as _SourceLike

__all__ = [
    "ArrowStreamExportable",
    "Contigs",
    "Exclude",
    "FieldDecl",
    "Interval",
    "RegionDecl",
    "RegionLike",
    "SeekableReader",
    "Selection",
    "SourceKnobs",
    "SourceLike",
    "TableLike",
]

# Each alias below is the object that oxbow's modules use. The classes
# above carry their own documentation.

TableLike: TypeAlias = _TableLike
"""A table, in any form that ``pyarrow.table`` reads: a pyarrow table,
batch or reader, an object with ``__arrow_c_stream__`` or ``__dataframe__``,
or a mapping of column names to columns. The pyarrow types are also
:class:`ArrowStreamExportable`; they are listed by name for the reader."""


Selection: TypeAlias = _Selection
"""A selection of keys by name: ``True`` (the argument's automatic choice),
``False`` (none, and the column is left out), ``"*"`` (every key that the
header declares), a list, tuple or NumPy array of names, or an
:class:`Exclude`."""


SourceLike: TypeAlias = _SourceLike
"""A file, in any form that a reader's constructor and
:func:`oxbow.io.as_source` take: a path or URL, the file's bytes, a binary
file object, an :mod:`oxbow.io` adapter, an object with its own
``read_ranges``, or an ``(fsspec filesystem, path)`` pair."""


Interval: TypeAlias = _Interval
"""A ``(chrom, start, end)`` interval, 0-based and half-open. ``end`` is
None for the end of the contig. The coordinates are integers, NumPy's
included; a bool is refused at runtime."""


RegionLike: TypeAlias = _RegionLike
"""One argument to :func:`oxbow.union`: a region string such as
``"chr1:10,001-11,000"``, an :data:`Interval`, a :class:`oxbow.Region`, a
table of intervals, or a list or iterator of these.

A tuple is always one interval, never a collection. The type says so: it
takes a list as anything iterable with list's ``reverse`` method, which a
tuple does not have. So a type checker refuses ``("chr1", "chr2")`` and
``("chr1", "0", "10")``, as the runtime does. A set or another iterable
without ``reverse`` is taken at runtime but refused by the type; pass a
list."""


RegionDecl: TypeAlias = _RegionDecl
"""What :meth:`oxbow.DataSource.with_regions` takes: anything
:func:`oxbow.union` takes as one argument (a string, an :data:`Interval`,
a :class:`oxbow.Region`, a table of intervals, or a list of these), read
as the union of its intervals; :func:`oxbow.unplaced`; or None for every
record. As for :data:`RegionLike`, a tuple is one interval, and a type
checker refuses a tuple that is not one."""
