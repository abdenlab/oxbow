"""The kernels: genomic aggregation over any Arrow input.

* :func:`rasterize` aggregates members, such as reads or features, over
  the bins of a grid.
* :func:`resample` computes statistics of a raster, such as a bigWig's
  signal, over the bins of a grid.
* :func:`slice` gives per-base values for each zone of a table.
* :func:`merge` joins the adjacent equal bins of a result into runs.
* :func:`resample_summaries` resamples zoom-level summaries onto a coarser
  grid.
* :func:`events`, :func:`filter` and :func:`with_column` prepare members
  for :func:`rasterize`.

The input is anything pyarrow can read as a table: a ``Table``, a
``RecordBatch``, a reader, a Polars frame, or anything with
``__arrow_c_stream__``. The output is a ``pyarrow.Table``.

The functions take a :class:`~oxbow.Grid`, from :func:`oxbow.grid` or
:func:`oxbow.disjoin`, which gives the bins and the shape of the result.
A call warns once when input rows lie on a contig not in the grid's
contigs, which are dropped, or extend past a contig whose length the grid
knows, which are cut to it. With ``stream=True``, a call returns its result
as a stream of batches in zone order.

A parameter that takes a list of names (``aggregates``, ``statistics`` and
``signal``) takes any iterable of them, such as a list, a tuple or a NumPy
array. It also takes a single string, which means a list of that one name.
A reader's key selection, such as ``tags=``, does not take a bare string,
because there ``"*"`` has a meaning of its own and the entries can carry
types.

Expressions
-----------
:func:`filter`, :func:`with_column` and the ``weight`` argument of
:func:`events` take an expression, written as a string. The expression is
evaluated once for each row of the input, over the row's values.

Names
    A name refers to a column of the input. A name starts with an ASCII
    letter (``a`` to ``z`` or ``A`` to ``Z``) or ``_``, and the rest of it
    holds ASCII letters, digits and ``_``. A ``.`` inside a name reads a
    field of a struct column: ``tags.NM`` is the field ``NM`` of the column
    ``tags``. In a row where the struct is null, its fields are null.

    A name can also be quoted in backticks. A quoted name holds any
    characters except a backtick, so it can name a column such as ``a-b``
    or ``é``: ```a-b` > 0``. Each part of a dotted name can be quoted, so
    ``info.`ExAC.Info.AN``` is the field ``ExAC.Info.AN`` of the struct
    column ``info``. There is no escape for a backtick, so a name that
    holds one cannot be written.

    The literal words are ``true``, ``false``, ``null`` and ``nan``, in
    either of the cases given under Literals. The operator words are
    ``and``, ``or``, ``not`` and ``is``. An unquoted name that is a
    literal word or an operator word is read as that word. To name a
    column of that name, quote it: ``filter(t, "null")`` keeps no rows,
    and ``filter(t, "`null`")`` reads the column ``null``. A quoted name
    is always a name.

Literals
    An integer is written in decimal digits, such as ``7``. A number with
    a decimal point or an exponent, such as ``1.5``, ``.5`` or ``1e3``, is
    a floating-point number. A string is written in single or double
    quotes, such as ``'chr1'``. A string has no escapes, so it cannot hold
    the quote character that encloses it. An integer literal is exact. It
    can be at most 2**64 - 1, the largest ``uint64``; a larger one is an
    error. The words ``true``, ``false``, ``null`` and ``nan`` are literals, and
    so are ``TRUE``, ``FALSE``, ``NULL`` and ``NaN``. There is no negative
    literal. ``-1`` is the operator ``-`` applied to ``1``.

Operators
    The table lists the operators from the loosest binding to the
    tightest. The operators in one row bind equally.

    =====================================  ============================
    Operator                               Meaning
    =====================================  ============================
    ``or``, ``||``                         either side is true
    ``and``, ``&&``                        both sides are true
    ``not``, ``!``                         negation of a condition
    ``==`` or ``=``, ``!=``, ``<``,        comparison
    ``<=``, ``>``, ``>=``
    ``|``                                  bitwise or of integers
    ``&``                                  bitwise and of integers
    ``+``, ``-``                           addition and subtraction
    ``*``, ``/``, ``%``                    multiplication, division and
                                           remainder
    ``-`` before a value                   negation of a number
    ``is null``, ``is not null`` after     null test
    a value
    ``(`` and ``)``                        grouping
    =====================================  ============================

    The operators in one row group from the left. The words ``or``,
    ``and``, ``not``, ``is`` and ``null`` in operators are lowercase, so
    ``x > 1 AND x < 3`` is an error.

    Three of these rules can surprise a reader who knows Python or C:

    * As in Python, the bitwise operators bind tighter than the
      comparisons. ``flags & 4 == 0`` means ``(flags & 4) == 0``, which is
      the reverse of C.
    * A comparison takes two operands only. Comparisons do not chain as
      they do in Python, so ``1 < 2 < 3`` is an error.
    * The null test binds tighter than arithmetic. ``m % 0 is null`` means
      ``m % (0 is null)``, so the null test of a remainder is written
      ``(m % 0) is null``.

Numbers
    ``+``, ``-``, ``*`` and ``%`` of two integers give an integer. Integer
    arithmetic and comparison are exact and do not wrap, so ``a + 1 > a``
    is true for the largest ``int64`` or ``uint64`` value. An integer
    result beyond about ±1.7e38 is computed as a floating-point number
    instead. ``/``
    always gives a floating-point number, so ``7 / 2`` is 3.5. Any other
    mix of numbers gives a floating-point number. ``&`` and ``|`` take two
    integers only. A bool counts as 1 or 0 in arithmetic and in
    comparisons with numbers. The result of ``%`` has the sign of its left
    operand, as in C, so ``-7 % 2`` is -1. An integer remainder by 0 is
    null. A floating-point division by 0 gives an infinity, and ``0 / 0``
    gives NaN. A comparison of an integer with a floating-point number is
    made in floating point.

Strings
    A string can be compared with another string only. Strings compare
    byte by byte, so ``'chr10' < 'chr2'`` is true. A comparison of a
    string with a number, such as ``chrom == 1``, is an error. The
    arithmetic and bitwise operators and the ``-`` before a value are
    errors with a string operand. ``not``, ``and`` and ``or`` read a string
    as a condition, as described under Conditions. The null tests take a
    value of any type.

Nulls
    An operator with a null operand gives null. The exceptions are ``and``,
    ``or`` and the null tests.

    * ``or`` is true when either side is true. Otherwise, it is null when
      either side is null, and false when neither is. So ``null or true``
      is true, and ``null or false`` is null.
    * ``and`` is false when either side is false. Otherwise, it is null
      when either side is null, and true when neither is. So
      ``null and false`` and ``false and null`` are false, and
      ``null and true`` is null.

    ``is null`` and ``is not null`` are true or false, never null. NaN is
    not null. ``x == nan`` is never true, and ``x != x`` is true where
    ``x`` is NaN.

Conditions
    :func:`filter` keeps a row when the expression is true for it. A row
    whose result is null is dropped. A result that is not a bool counts as
    true when it is a number other than 0 and not NaN, or a string that is
    not empty. So ``filter(reads, "mapping_quality")`` keeps the rows
    whose ``mapping_quality`` is not 0 and not null. ``not``, ``and`` and
    ``or`` apply the same rule to their operands.

Values
    :func:`with_column` and the ``weight`` of :func:`events` take the
    result as a number, in a ``float64`` column. A bool gives 1.0 or 0.0.
    An integer above 2**53 is rounded to the nearest ``float64`` value
    there, although the expression computed it exactly.
    A string or a null gives null, so ``with_column(t, "v", "chrom")``
    gives a column of nulls. :func:`events` gives no members for a record
    whose weight is null.

Column types
    An expression can read a column of these types: an integer of any
    width, signed or unsigned, ``float32``, ``float64``, ``bool``,
    ``string``, ``large_string``, ``string_view``, and a dictionary of
    any of these types. A BAM file's ``chrom`` is a dictionary of
    ``string``. A Polars string column arrives as ``string_view``, and a
    Polars ``Categorical`` column as a dictionary of ``string_view``. An
    integer column is read exactly, whatever its width. Naming a column of
    any other type, such as the list column ``cigar`` or a ``binary``
    column, is an error.

Errors
    Every error in an expression raises ``ValueError``. These are the
    errors:

    * The expression holds a character that the language does not use,
      such as ``@`` or ``?``.
    * The expression is incomplete, such as ``mapping_quality >``, or a
      string or a quoted name is not closed.
    * An integer literal is larger than 2**64 - 1.
    * Text follows a complete expression, such as ``AND`` in
      ``x > 1 AND x < 3``.
    * A name is not a column of the input, or a dotted name reads a field
      that the struct does not have.
    * A name refers to a column of a type that expressions cannot read.
    * An operator is applied to values it does not take, such as ``+`` to
      a string, or ``-`` before a bool.

    A message quotes the expression. A position in a message counts
    characters from 0, so ``bad character at 4`` in ```é` @ 1`` is the
    ``@``.

    The names and the column types are checked before any row is read, so
    a missing column is reported for a table with no rows. An operator is
    checked on the values of a row when the row is evaluated. Such an
    error is not raised for a table with no rows. It is not raised for a
    row where ``and`` or ``or`` does not need its right side either.

Examples
    >>> import pyarrow as pa
    >>> import oxbow as ox
    >>> reads = pa.table({
    ...     "chrom": ["chr1", "chr1", "chr2", "chr2"],
    ...     "flags": [0, 4, 16, 1024],
    ...     "mapping_quality": [60, 0, None, 30],
    ... })

    The mapped reads, whose flag 0x4 is not set:

    >>> ox.filter(reads, "flags & 4 == 0").column("flags").to_pylist()
    [0, 16, 1024]

    The reads on ``chr1`` with a mapping quality of 30 or more:

    >>> ox.filter(reads, "mapping_quality >= 30 and chrom == 'chr1'").to_pydict()
    {'chrom': ['chr1'], 'flags': [0], 'mapping_quality': [60]}

    The reads without a mapping quality:

    >>> ox.filter(reads, "mapping_quality is null").column("flags").to_pylist()
    [16]

    A value computed for each read. A null input gives a null value:

    >>> t = ox.with_column(reads, "w", "mapping_quality / 60")
    >>> t.column("w").to_pylist()
    [1.0, 0.0, None, 0.5]

    A name that is not a plain word, such as a column ``read-group``, is
    quoted in backticks:

    >>> groups = reads.append_column("read-group", pa.array(["a", "b", "a", "b"]))
    >>> ox.filter(groups, "`read-group` == 'a'").column("flags").to_pylist()
    [0, 16]
"""

from __future__ import annotations

import json
import math
import warnings
from collections.abc import Iterable, Iterator, Mapping
from typing import Any, Literal, SupportsIndex, TypeAlias, overload

import pyarrow as pa
import pyarrow.compute as pc

from . import _core
from ._base import DataSource

# Grid is imported under a private name, so that it is documented once, as
# oxbow.Grid, and not again as a name of this module.
from ._grid import Grid as _Grid
from ._grid import _as_table, _known_contigs
from ._grid import grid as _grid
from ._regions import Region, Unplaced, union
from ._types import TableLike

# The argument types of the public functions. They are defined at runtime,
# not under TYPE_CHECKING, so that typing.get_type_hints resolves a
# signature that names them (see docs/python-api.md).
# An input: an oxbow reader, or anything that exports Arrow.
_Data: TypeAlias = TableLike | DataSource
# A strand dict: one input for the + zones of an oriented grid, one for the
# - zones.
_Stranded: TypeAlias = Mapping[Literal["+", "-"], _Data]
# "count", "bases_covered", (name, column), or a dict with "name" and,
# optionally, "column" and "as".
_Aggregate: TypeAlias = str | tuple[str, str] | Mapping[str, str]


def _names(value) -> list:
    """A name list: one string is a list of that one name. The string test
    comes first, so that a string is not read as its characters."""
    if isinstance(value, str):
        return [value]
    return list(value)


def _aggregate(i: int, a) -> Any:
    """``"count"``, ``"bases_covered"``, ``(name, column)`` or a dict with
    ``name`` and, optionally, ``column`` and ``as``. The core checks the
    entry's values; its shape is checked here so that the message is
    written in Python's terms."""
    if isinstance(a, Mapping):
        if "name" not in a or any(k not in ("name", "column", "as") for k in a):
            raise ValueError(
                f"aggregates[{i}]: {dict(a)!r} is not an aggregate; a dict has "
                'a "name" and, optionally, a "column" and an "as"'
            )
        return dict(a)
    if isinstance(a, str) or (isinstance(a, (tuple, list)) and len(a) == 2):
        return a
    raise TypeError(
        f"aggregates[{i}]: {a!r} is not an aggregate; write a name such as "
        '"count", a (name, column) pair such as ("sum", "score"), or a dict'
    )


# The most zones that one state computes when a reader is read over the
# grid's regions. Each group's regions are read once, as one declaration.
_ZONES_PER_GROUP = 4096


def _is_strand_dict(data: object) -> bool:
    """Whether ``data`` is a strand dict, ``{"+": a, "-": b}``. A table
    given as a mapping of columns has ``chrom``, ``start`` and ``end``, so
    the two cannot be confused."""
    return isinstance(data, Mapping) and set(data) == {"+", "-"}


def _by_regions(data: object) -> bool:
    """Whether ``data`` is read over each group's regions: an oxbow reader
    with an index, which reads a region without reading the whole file,
    and which has not declared the unplaced records. One partition is read
    as it is, since its regions are fixed."""
    return (
        isinstance(data, DataSource)
        and data.has_index
        and data._partition is None
        and not isinstance(data.regions, Unplaced)
    )


def _intersect(a: Region, b: Region) -> Region:
    """The intervals that ``a`` and ``b`` share. An open end (None) runs to
    the end of the contig."""
    inf = float("inf")
    out = []
    for chrom in sorted(
        {c for c, _, _ in a._intervals} & {c for c, _, _ in b._intervals}
    ):
        xs = [(s, inf if e is None else e) for c, s, e in a._intervals if c == chrom]
        ys = [(s, inf if e is None else e) for c, s, e in b._intervals if c == chrom]
        i = j = 0
        while i < len(xs) and j < len(ys):
            lo, hi = max(xs[i][0], ys[j][0]), min(xs[i][1], ys[j][1])
            if lo < hi:
                out.append((chrom, lo, None if hi == inf else hi))
            if xs[i][1] < ys[j][1]:
                i += 1
            else:
                j += 1
    return Region._of(out)


def _narrowed(wanted: Region, declared: Region) -> tuple[Region, bool]:
    """What to read for the records that overlap both ``wanted``, the
    regions of a grid's bins, and ``declared``, a reader's own; and whether
    to keep only those that overlap ``declared`` afterward.

    A record can overlap both where the two do not meet, so reading their
    intersection would miss it. On each contig, one of the two is read
    whole: the smaller, or ``wanted`` when ``declared`` holds all of it.
    Rows outside ``wanted`` need no check, since the bins leave them out."""

    def by_contig(region: Region) -> dict[str, list]:
        out: dict[str, list] = {}
        for i in region._intervals:
            out.setdefault(i[0], []).append(i)
        return out

    def bases(intervals: list) -> float:
        return sum(math.inf if e is None else e - s for _, s, e in intervals)

    ours, theirs = by_contig(wanted), by_contig(declared)
    both = by_contig(_intersect(wanted, declared))
    read: list = []
    check = False
    for chrom in ours.keys() & theirs.keys():
        if both.get(chrom) == ours[chrom]:
            read += ours[chrom]
        elif bases(theirs[chrom]) <= bases(ours[chrom]):
            read += theirs[chrom]
        else:
            read += ours[chrom]
            check = True
    return Region._of(read), check


def _input_columns(
    op: str, request: dict[str, Any], schema: pa.Schema
) -> list[str] | None:
    """The columns of a reader that the operation reads, so that the reader
    decodes no others; None for every column."""
    if op == "resample_summaries":
        return None
    names = ["chrom", "start", "end"]
    if op == "resample":
        names += request["signal"]
    else:
        for a in request["aggregates"]:
            column = (
                a.get("column")
                if isinstance(a, dict)
                else a[1]
                if not isinstance(a, str)
                else None
            )
            if column is not None:
                names.append(column)
    names = list(dict.fromkeys(names))
    # A name the reader lacks is left for the kernel to report.
    return names if all(n in schema.names for n in names) else None


class _Input:
    """One input of a call: what its operator is set up from, and the
    batches that it pushes for a zone group."""

    def __init__(self, data: _Data, op: str, request: dict[str, Any]) -> None:
        self.by_regions = _by_regions(data)
        self.contigs: set[str] = set()
        self.rows = 0
        if isinstance(data, DataSource):
            self.reader: DataSource | None = data
            self.columns = _input_columns(op, request, data.schema)
            full = data.schema
            self.schema = (
                full
                if self.columns is None
                else pa.schema([full.field(n) for n in self.columns])
            )
            self.table: pa.Table | None = None
            self.stream: pa.RecordBatchReader | None = None
        else:
            self.reader = None
            self.columns = None
            if isinstance(data, pa.RecordBatchReader):
                self.table, self.stream = None, data
            elif isinstance(data, (pa.Table, pa.RecordBatch)):
                self.table, self.stream = pa.table(data), None
            elif hasattr(data, "__arrow_c_stream__") and not isinstance(data, Mapping):
                # Any object with __arrow_c_stream__, such as a Polars frame;
                # the hasattr test does not narrow the type for pyright.
                stream = pa.RecordBatchReader.from_stream(data)  # pyright: ignore[reportArgumentType] -- see above
                self.table, self.stream = None, stream
            else:
                # pyarrow-stubs leave out an object with __dataframe__ and
                # a mapping of names to columns of any kind, which pa.table
                # reads.
                self.table, self.stream = pa.table(data), None  # pyright: ignore[reportArgumentType, reportCallIssue] -- see above
            if self.table is not None:
                self.schema = self.table.schema
            else:
                assert self.stream is not None
                self.schema = self.stream.schema

    def batches(self, regions: list[tuple[str, int, int]]) -> Iterator[pa.RecordBatch]:
        """The batches to push for a group whose bins read ``regions``."""
        if self.reader is not None:
            reader = self.reader
            if self.by_regions:
                if not regions:
                    return
                wanted, declared, check = union(regions), reader.regions, False
                if declared is not None:
                    assert isinstance(declared, Region)  # by _by_regions
                    wanted, check = _narrowed(wanted, declared)
                if not wanted._intervals:
                    return
                reader = reader.with_regions(wanted)
                if check:
                    assert isinstance(declared, Region)
                    # A group's rows are all held at once in any case.
                    rows = reader.scan(columns=self.columns)
                    kept = _core.overlapping(rows, declared._intervals)
                    yield from pa.table(kept).to_batches()
                    return
            yield from reader.scan(columns=self.columns)
        elif self.table is not None:
            yield from self.table.to_batches()
        else:
            assert self.stream is not None
            stream, self.stream = self.stream, None
            # A stream is read once, and noted as it goes.
            for b in stream:
                self.note(b)
                yield b

    def note(self, batch: pa.RecordBatch) -> None:
        """Counts an in-memory batch, and the contigs that it lies on."""
        self.rows += batch.num_rows
        if batch.num_rows:
            chrom = (
                batch.column(batch.schema.get_field_index("chrom"))
                if "chrom" in batch.schema.names
                else None
            )
            if chrom is not None:
                self.contigs.update(
                    str(v) for v in pc.unique(chrom).to_pylist() if v is not None
                )


def _warn(
    counts: dict[str, int],
    groups: int,
    inputs: list[_Input],
    grid_contigs: set[str],
    stacklevel: int,
) -> None:
    """One warning for a call, when its input had rows that the output has
    no place for."""
    parts = []
    if counts["unknown_contig"]:
        parts.append(
            f"{counts['unknown_contig']} lie on a contig not in the grid's contigs and were dropped"
        )
    if counts["clipped"]:
        parts.append(f"{counts['clipped']} extend past their contig and were cut to it")
    if counts["null_locus"]:
        parts.append(
            f"{counts['null_locus']} have a null chrom, start or end and were dropped"
        )
    # A row in two groups' regions is read by both.
    lead = "at least " if groups > 1 else ""
    message = f"input rows: {lead}" + f"; {lead}".join(parts) if parts else ""
    for x in inputs:
        if x.reader is None and x.rows and not (x.contigs & grid_contigs):
            note = "no input row lies on a contig of the grid's zones; check the contig names"
            message = f"{message}. {note}" if message else note
    if message:
        warnings.warn(message, stacklevel=stacklevel)


def _execute(
    op: str,
    data: _Data | _Stranded,
    grid: object,
    request: dict[str, Any],
    stream: bool,
    *,
    drop: tuple[str, ...] = (),
) -> pa.Table | pa.RecordBatchReader:
    """Runs ``op`` over the grid's zone groups, in zone order, and gives the
    result as a table or, with ``stream``, as a stream of the groups'
    batches. An oxbow reader with an index is read only over each group's
    regions; any other input is read once, as one group."""
    if not isinstance(grid, _Grid):
        raise TypeError(
            f"grid must be a Grid, from ox.grid(...) or ox.disjoin(...), not {type(grid).__name__}"
        )
    if _is_strand_dict(data):
        if op != "resample":
            raise TypeError(
                f"{op} takes one input; a strand dict is taken by resample and slice"
            )
        given = {"+": data["+"], "-": data["-"]}  # pyright: ignore[reportIndexIssue] -- a strand dict
    else:
        given = {None: data}
    core = grid._core
    # The one contig check, against each reader's header, before any read.
    for x in given.values():
        contigs = _known_contigs(x)
        if contigs is not None:
            core = core.check_contigs(contigs)
    text = json.dumps(request)
    inputs = {k: _Input(x, op, request) for k, x in given.items()}  # pyright: ignore[reportArgumentType] -- one input each
    ops = {k: _core.Operator(op, core, text, x.schema, k) for k, x in inputs.items()}
    if len(ops) == 2:
        _core.check_strand_pair(ops["+"], ops["-"])
    by_regions = all(x.by_regions for x in inputs.values())
    n = math.ceil(core.n_zones() / _ZONES_PER_GROUP) if by_regions else 1
    groups = core.groups(max(n, 1))
    first = next(iter(ops.values()))
    schema = pa.schema(first.output_schema())
    keep = [i for i, f in enumerate(schema) if f.name not in drop]
    if drop:
        schema = pa.schema([schema.field(i) for i in keep], metadata=schema.metadata)
    for x in inputs.values():
        if x.table is not None:
            for b in x.table.to_batches():
                x.note(b)
    grid_contigs = set(core.contig_names())

    def run(stacklevel: int) -> Iterator[pa.RecordBatch]:
        counts = {"unknown_contig": 0, "clipped": 0, "null_locus": 0}
        for group in groups:
            outs = {}
            for k, o in ops.items():
                state = o.state(group)
                for b in inputs[k].batches(o.regions(group)):
                    state.push(pa.Table.from_batches([b]))
                out, c = state.finish()
                for key in counts:
                    counts[key] += c[key]
                outs[k] = pa.table(out)
            if len(outs) == 2:
                table = pa.table(
                    _core.interleave_strands(ops["+"], group, outs["+"], outs["-"])
                )
            else:
                table = outs[None]
            if drop:
                table = table.select(keep).replace_schema_metadata(schema.metadata)
            yield from table.to_batches()
        _warn(counts, len(groups), list(inputs.values()), grid_contigs, stacklevel)

    if stream:
        return pa.RecordBatchReader.from_batches(schema, run(stacklevel=2))
    return pa.Table.from_batches(list(run(stacklevel=4)), schema=schema)


@overload
def rasterize(
    data: _Data,
    *,
    grid: _Grid,
    aggregates: str | Iterable[_Aggregate],
    stream: Literal[False] = False,
) -> pa.Table: ...


@overload
def rasterize(
    data: _Data,
    *,
    grid: _Grid,
    aggregates: str | Iterable[_Aggregate],
    stream: Literal[True],
) -> pa.RecordBatchReader: ...


@overload
def rasterize(
    data: _Data,
    *,
    grid: _Grid,
    aggregates: str | Iterable[_Aggregate],
    stream: bool,
) -> pa.Table | pa.RecordBatchReader: ...


def rasterize(
    data: _Data,
    *,
    grid: _Grid,
    aggregates: str | Iterable[_Aggregate],
    stream: bool = False,
) -> pa.Table | pa.RecordBatchReader:
    """Aggregate members over the bins of a grid.

    A member, such as a read or a feature, belongs to every bin that it
    shares a base with.

    Parameters
    ----------
    data : table-like
        The input: an oxbow reader, a pyarrow ``Table``, ``RecordBatch`` or
        reader, a Polars frame, or anything with ``__arrow_c_stream__``. Its
        ``chrom``, ``start`` and ``end`` columns must be 0-based and
        half-open.
    grid : Grid
        The bins and the shape of the result, from :func:`oxbow.grid` or
        :func:`oxbow.disjoin`.
    aggregates : str or iterable
        What to compute for each bin: ``"count"``, the number of members;
        ``"bases_covered"``, the number of the bin's bases that some member
        covers; or ``("sum", column)``, the sum of a column over the
        members, skipping null and NaN. A dict ``{"name": ..., "column":
        ..., "as": ...}`` also names the output column.
    stream : bool, optional [default: False]
        Whether to return the result as a stream of batches in zone order,
        rather than as one table.

    Returns
    -------
    pyarrow.Table or pyarrow.RecordBatchReader
        The output, in the grid's layout; see Notes. With ``stream=True``,
        the same rows as a stream of batches.

    Raises
    ------
    ValueError
        If an aggregate has an unknown value. If ``data`` lacks a column
        that the call names, such as ``chrom`` or a summed column. If a
        ``start`` column is labeled 1-based. If ``data`` is a reader whose
        header lists every contig it has, and a zone of the grid lies on a
        contig it lacks; this is raised before anything is read.
    TypeError
        If ``grid`` is not a :class:`~oxbow.Grid`, or ``data`` cannot be
        read as a table.

    Notes
    -----
    Members are cut to their contig where its length is known: on a grid
    on the contigs, on a disjoin whose contigs have lengths, whether given
    as ``contigs=`` or taken from a reader, and on any grid when ``data``
    is a reader whose header lists every contig it has. Empty bins are 0
    under every aggregate. A bin wholly outside its contig is an empty
    bin.

    An oxbow reader with an index is read only over the regions that the
    grid's bins read, and only the columns that the call needs are
    decoded. The zones are computed in groups of up to 4096 zones, and each
    group's regions are read once. Any other input is read once. With
    ``stream=True``, each group's output is a batch of the stream, as soon
    as the group is computed.

    A call warns once when input rows had no place in the output: rows on
    a contig outside the grid's contig list, which are counted only on a
    grid on the contigs and on a disjoin without zones that has a contig
    list; rows that extend past their contig, which are cut to it; and rows
    with a null ``chrom``, ``start`` or ``end``. When a reader was read in
    several groups, a row in two groups' regions is counted twice, so the
    counts are minimums. It also warns when no row of an in-memory input
    lies on a contig of the grid's zones, which is usually a naming
    mismatch such as ``chr1`` and ``1``.

    In run form, the output has one row per bin, with ``chrom``, ``start``,
    ``end`` and the aggregates, in zone order and then bin order. In zone
    form, it has one row per zone, with ``chrom``, ``start``, ``end`` and
    one list per aggregate. :meth:`Grid.as_zones` lists the other columns
    and the list types.

    Examples
    --------
    Read depth in 1 kb bins::

        reads = bam.with_regions("chr1").read(columns=["chrom", "start", "end"])
        depth = ox.rasterize(
            reads, grid=ox.grid(contigs=bam.contigs, bin_size=1000),
            aggregates="count",
        )
    """
    request = {
        "aggregates": [_aggregate(i, a) for i, a in enumerate(_names(aggregates))]
    }
    return _execute("rasterize", data, grid, request, stream)


@overload
def resample(
    data: _Data | _Stranded,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    signal: str | Iterable[str] = (),
    stream: Literal[False] = False,
) -> pa.Table: ...


@overload
def resample(
    data: _Data | _Stranded,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    signal: str | Iterable[str] = (),
    stream: Literal[True],
) -> pa.RecordBatchReader: ...


@overload
def resample(
    data: _Data | _Stranded,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    signal: str | Iterable[str] = (),
    stream: bool,
) -> pa.Table | pa.RecordBatchReader: ...


def resample(
    data: _Data | _Stranded,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    signal: str | Iterable[str] = (),
    stream: bool = False,
) -> pa.Table | pa.RecordBatchReader:
    """Compute statistics of a raster over the bins of a grid.

    A raster is a table of runs, each an interval with one value per value
    column, such as a bigWig's signal. Its rows must not overlap inside
    the grid's zones.

    Parameters
    ----------
    data : table-like or dict
        The input: an oxbow reader, a pyarrow ``Table``, ``RecordBatch`` or
        reader, a Polars frame, or anything with ``__arrow_c_stream__``. Its
        ``chrom``, ``start`` and ``end`` columns must be 0-based and
        half-open. On an oriented grid, it can also be a strand dict
        ``{"+": a, "-": b}``: ``a`` is read for the ``+`` zones and ``b``
        for the ``-`` zones. Every zone must then be on ``+`` or ``-``, and
        ``a`` and ``b`` must give the same value columns.
    grid : Grid
        The bins and the shape of the result, from :func:`oxbow.grid` or
        :func:`oxbow.disjoin`.
    statistics : str or iterable of str
        What to compute for each bin and value column: ``"value"``, the one
        value of a bin that no run edge crosses; the six base statistics
        ``"bases_covered"``, ``"nan_count"``, ``"sum"``, ``"sum_squares"``,
        ``"min"`` and ``"max"``, or ``"summary"`` for all six; and
        ``"mean"``, ``"mean0"`` (the mean with uncovered bases as 0),
        ``"std"`` and ``"coverage_frac"``.
    signal : str or iterable of str, optional
        The names of the raster's value columns. The call must name at least
        one.
    stream : bool, optional [default: False]
        Whether to return the result as a stream of batches in zone order,
        rather than as one table.

    Returns
    -------
    pyarrow.Table or pyarrow.RecordBatchReader
        The output, in the grid's layout, as for :func:`rasterize`. With
        ``stream=True``, the same rows as a stream of batches. The input is
        read, and the call warns, as :func:`rasterize` does.

    Raises
    ------
    ValueError
        If ``signal`` names no column. If the input is not a raster,
        because two of its rows share a base inside a zone. If ``"value"``
        is asked for a bin that a run starts or ends inside. If a statistic
        has an unknown value. If ``data`` lacks a column that the call
        names, such as ``chrom`` or a value column. If a ``start`` column is labeled
        1-based. If two value columns of the output have the same name. If
        ``data`` is a reader whose header lists every contig it has, and a
        zone of the grid lies on a contig it lacks; this is raised before
        anything is read.
    TypeError
        If ``grid`` is not a :class:`~oxbow.Grid`, or ``data`` cannot be
        read as a table.

    Notes
    -----
    NaN values count in ``bases_covered`` and ``nan_count``, and are left
    out of the other statistics.

    In an empty bin, ``bases_covered``, ``nan_count``, ``sum``,
    ``sum_squares``, ``mean0`` and ``coverage_frac`` are 0, and ``mean``,
    ``min``, ``max``, ``std`` and ``value`` are null. A bin wholly outside
    its contig is an empty bin. A bin that crosses the contig's start or
    end is computed from its bases inside the contig, and ``mean0`` and
    ``coverage_frac`` divide by the bin's full width.

    With one value column, each statistic is a column named after the
    statistic, except ``"value"``, which keeps the value column's name.
    With several value columns, each is a struct column named after the
    value column, with one field per statistic.
    """
    request = {"signal": _names(signal), "statistics": _names(statistics)}
    return _execute("resample", data, grid, request, stream)


@overload
def resample_summaries(
    data: _Data,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    exact: bool = False,
    stream: Literal[False] = False,
) -> pa.Table: ...


@overload
def resample_summaries(
    data: _Data,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    exact: bool = False,
    stream: Literal[True],
) -> pa.RecordBatchReader: ...


@overload
def resample_summaries(
    data: _Data,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    exact: bool = False,
    stream: bool,
) -> pa.Table | pa.RecordBatchReader: ...


def resample_summaries(
    data: _Data,
    *,
    grid: _Grid,
    statistics: str | Iterable[str],
    exact: bool = False,
    stream: bool = False,
) -> pa.Table | pa.RecordBatchReader:
    """Resample zoom-level summaries onto a coarser grid.

    The input is a table of the six base statistics, such as a zoom level
    of a bigWig file. A record that crosses a bin's edge is split between
    the bins it overlaps; see Notes. With ``exact=True``, each input record
    must lie inside one output bin instead.

    Parameters
    ----------
    data : table-like
        The input: an oxbow reader, a pyarrow ``Table``, ``RecordBatch`` or
        reader, a Polars frame, or anything with ``__arrow_c_stream__``. Its
        ``chrom``, ``start`` and ``end`` columns must be 0-based and
        half-open.
    grid : Grid
        The bins and the shape of the result, from :func:`oxbow.grid` or
        :func:`oxbow.disjoin`.
    statistics : str or iterable of str
        The statistics to compute, as for :func:`resample`.
    exact : bool, optional [default: False]
        Whether every input record must lie inside one output bin. By
        default, a record that crosses a bin's edge is weighted by its
        overlap with each bin, which approximates the merge; see Notes.
    stream : bool, optional [default: False]
        Whether to return the result as a stream of batches in zone order,
        rather than as one table.

    Returns
    -------
    pyarrow.Table or pyarrow.RecordBatchReader
        The output, in the grid's layout. With ``stream=True``, the same
        rows as a stream of batches. The input is read, and the call warns,
        as :func:`rasterize` does.

    Raises
    ------
    ValueError
        If ``exact`` is True and an input record crosses an output bin's
        edge. The message starts with ``misaligned``. If the input lacks
        one of the six base statistic columns, or ``chrom``, ``start`` or
        ``end``. If ``statistics`` names ``"value"`` or an unknown
        statistic. If a ``start`` column is labeled 1-based. If ``data`` is
        a reader whose header lists every contig it has, and a zone of the
        grid lies on a contig it lacks; this is raised before anything is
        read.
    TypeError
        If ``grid`` is not a :class:`~oxbow.Grid`, or ``data`` cannot be
        read as a table.

    See Also
    --------
    BigWigFile.level_for : The coarsest zoom level for a bin size.

    Notes
    -----
    By default, the merge assumes that each record's values are spread
    evenly over its extent. A record ``[s, e)`` that overlaps the bin
    ``[a, b)`` contributes the fraction
    ``f = (min(e, b) - max(s, a)) / (e - s)`` of its ``bases_covered``,
    ``nan_count``, ``sum`` and ``sum_squares`` to that bin. Its ``min`` and
    ``max`` are taken whole. A record inside one bin contributes whole, so
    input that lies inside the bins gives the exact merge.

    ``bases_covered`` and ``nan_count`` are integers. In a bin that a split
    record reaches, the weighted count of numeric bases
    ``n = bases_covered - nan_count`` is rounded up, and ``sum`` and
    ``sum_squares`` are multiplied by ``ceil(n) / n``. The bin's
    ``bases_covered`` is the weighted count rounded up, and its
    ``nan_count`` is ``bases_covered - ceil(n)``, which lies between the
    weighted ``nan_count`` rounded down and rounded up. With a null
    ``nan_count``, as in every bbi zoom level, ``n`` equals the weighted
    ``bases_covered``, and the rule is the one kent and pybigtools use. A count within a relative
    ``1e-9`` of a whole number is taken as that number.

    The rule keeps ``mean`` and ``std``: both divide a rescaled sum by the
    rounded count of numeric bases, so the factor cancels. The other
    statistics shift by less than one base's worth per bin: ``sum`` moves
    away from 0 by less than ``|mean|``, ``bases_covered`` gains less
    than 1, and ``coverage_frac`` less than ``1 / width``. With a null
    ``nan_count``, ``mean0`` moves away from 0 by less than
    ``|mean| / width``; with a counted one, the rounding of ``nan_count``
    also changes its denominator, and ``mean0`` can move further. Totals of ``sum`` and ``bases_covered`` over the bins are
    therefore not conserved.

    :meth:`BigWigFile.level_for` chooses a zoom level for a bin size. When
    it gives None, no level is fine enough, and the base data is resampled
    instead. Here ``view`` is the regions to read and ``zones`` the zones
    of the bins::

        bw = ox.BigWigFile("x.bw")
        g = ox.grid(zones, bin_size=1000)
        level = bw.level_for(g.bin_size)
        if level is None:
            t = ox.resample(bw.with_regions(view).read(), grid=g,
                            signal="value", statistics="mean")
        else:
            summ = bw.zoom(level).with_regions(view).read()
            t = ox.resample_summaries(summ, grid=g, statistics="mean")
    """
    request: dict[str, Any] = {"statistics": _names(statistics)}
    # Sent only when True: without it, the core's default is the weighted
    # merge.
    if exact:
        request["exact"] = True
    return _execute("resample_summaries", data, grid, request, stream)


@overload
def slice(
    data: _Data | _Stranded,
    zones: TableLike,
    *,
    signal: str | Iterable[str] = (),
    orient: str | None = None,
    stream: Literal[False] = False,
) -> pa.Table: ...


@overload
def slice(
    data: _Data | _Stranded,
    zones: TableLike,
    *,
    signal: str | Iterable[str] = (),
    orient: str | None = None,
    stream: Literal[True],
) -> pa.RecordBatchReader: ...


@overload
def slice(
    data: _Data | _Stranded,
    zones: TableLike,
    *,
    signal: str | Iterable[str] = (),
    orient: str | None = None,
    stream: bool,
) -> pa.Table | pa.RecordBatchReader: ...


def slice(
    data: _Data | _Stranded,
    zones: TableLike,
    *,
    signal: str | Iterable[str] = (),
    orient: str | None = None,
    stream: bool = False,
) -> pa.Table | pa.RecordBatchReader:
    """Give the per-base values of a raster for each zone of a table.

    This is :func:`resample` with the statistic ``"value"`` over
    ``ox.grid(zones, bin_size=1, orient=orient).as_zones()``.

    Parameters
    ----------
    data : table-like or dict
        The input: an oxbow reader, a pyarrow ``Table``, ``RecordBatch`` or
        reader, a Polars frame, or anything with ``__arrow_c_stream__``. Its
        ``chrom``, ``start`` and ``end`` columns must be 0-based and
        half-open. On an oriented grid, it can also be a strand dict
        ``{"+": a, "-": b}``: ``a`` is read for the ``+`` zones and ``b``
        for the ``-`` zones. Every zone must then be on ``+`` or ``-``, and
        ``a`` and ``b`` must give the same value columns.
    zones : table-like
        The zones: a table with ``chrom``, ``start`` and ``end`` columns,
        0-based and half-open, and any other columns. A zone is sliced as
        given, even where it runs past its contig.
    signal : str or iterable of str, optional
        The names of the raster's value columns. The call must name at least
        one.
    orient : str, optional
        The name of the zone table's strand column. The values of a zone
        on the ``-`` strand are reversed, and the output has a
        ``reversed`` column.
    stream : bool, optional [default: False]
        Whether to return the result as a stream of batches in zone order,
        rather than as one table.

    Returns
    -------
    pyarrow.Table or pyarrow.RecordBatchReader
        One row per zone, in the order of ``zones``, with ``chrom``,
        ``start``, ``end``, ``reversed`` when ``orient`` is given, and the
        values. The values hold one element per base, null where no run
        covers the base, as past the contig's end. With one value column, they are a list column named
        after the value column. With several value columns, each value
        column is a struct column named after it, with one field
        ``"value"`` that holds the list. With ``stream=True``, the same
        rows as a stream of batches. The input is read, and the call warns,
        as :func:`rasterize` does.

    Raises
    ------
    ValueError
        If ``signal`` names no column. If the input is not a raster,
        because two of its rows share a base inside a zone. If ``data`` or
        ``zones`` lacks a column that the call names, such as ``chrom``, a
        value column or ``orient``. If a ``start`` column is labeled
        1-based. If two value columns of the output have the same name. If
        a zone is not valid.
        If ``data`` is a reader whose header lists every contig it has, and
        a zone lies on a contig it lacks.
    TypeError
        If ``data`` or ``zones`` cannot be read as a table.

    See Also
    --------
    FastaFile.slices : The bases of a FASTA file for each zone.
    """
    names = _names(signal)
    if not names:
        raise ValueError("slice needs the value columns named: give signal")
    g = _grid(zones, bin_size=1, orient=orient).as_zones()
    request = {"signal": names, "statistics": ["value"]}
    # Each zone's lists have one element per base, so the grid's constant
    # bin_size of 1 says nothing.
    return _execute("resample", data, g, request, stream, drop=("bin_size",))


def _batches(data: TableLike) -> tuple[pa.Schema, Iterator[pa.RecordBatch]]:
    """The schema and the batches of any Arrow input, read once."""
    if isinstance(data, pa.RecordBatchReader):
        return data.schema, iter(data)
    if isinstance(data, (pa.Table, pa.RecordBatch)):
        t = pa.table(data)
        return t.schema, iter(t.to_batches())
    if hasattr(data, "__arrow_c_stream__") and not isinstance(data, Mapping):
        # The hasattr test does not narrow the type for pyright.
        r = pa.RecordBatchReader.from_stream(data)  # pyright: ignore[reportArgumentType] -- see above
        return r.schema, iter(r)
    # pyarrow-stubs leave out an object with __dataframe__ and a mapping of
    # names to columns of any kind, which pa.table reads.
    t = pa.table(data)  # pyright: ignore[reportArgumentType, reportCallIssue] -- see above
    return t.schema, iter(t.to_batches())


@overload
def merge(
    bins: TableLike, *, drop_gaps: bool = False, stream: Literal[False] = False
) -> pa.Table: ...


@overload
def merge(
    bins: TableLike, *, drop_gaps: bool = False, stream: Literal[True]
) -> pa.RecordBatchReader: ...


@overload
def merge(
    bins: TableLike, *, drop_gaps: bool = False, stream: bool
) -> pa.Table | pa.RecordBatchReader: ...


def merge(
    bins: TableLike, *, drop_gaps: bool = False, stream: bool = False
) -> pa.Table | pa.RecordBatchReader:
    """Merge the adjacent equal bins of a run-form result into runs.

    Two bins join when they touch, lie on the same contig, have the same
    ``zone_id`` when the result has one, and have equal statistics. A null
    equals a null, and a NaN equals a NaN.

    Parameters
    ----------
    bins : table-like
        A run-form result of :func:`rasterize`, :func:`resample` or
        :func:`resample_summaries`, in its order: a table, or a stream such
        as a result with ``stream=True``.
    drop_gaps : bool, optional [default: False]
        Whether to drop the gaps first. A gap is a bin whose statistics are
        all 0 or null, as every statistic of an empty bin is. Bins that a
        dropped gap separated do not join.
    stream : bool, optional [default: False]
        Whether to return the runs as a stream of batches, read as the
        input is.

    Returns
    -------
    pyarrow.Table or pyarrow.RecordBatchReader
        The runs, with the input's columns except ``bin``, since a run
        spans bins.

    Raises
    ------
    ValueError
        If ``bins`` is not in run form: it lacks ``chrom``, ``start`` or
        ``end``, or it has a zone-form column such as a list of statistics.

    Notes
    -----
    Without ``drop_gaps``, the result covers every bin, as bedtools
    ``genomecov -bga`` does; with it, only the covered runs, as ``-bg``
    does. A covered bin whose statistics are all 0, such as a bin with a
    ``sum`` of 0 and no other statistic, is also a gap. Ask for ``count``
    or ``bases_covered`` as well to keep such bins: those are not 0 on a
    covered bin.

    Without ``zone_id``, zones that touch end to end can merge. A grid with
    :meth:`~oxbow.Grid.with_zone_id` keeps them apart.

    :func:`oxbow.union` is something else: it merges intervals into a
    region to read, whatever their values.

    Examples
    --------
    Depth as a bedGraph, from the disjoin of the reads::

        depth = ox.rasterize(reads, grid=ox.disjoin(reads), aggregates="count")
        runs = ox.merge(depth, drop_gaps=True)
    """
    schema, batches = _batches(bins)
    m = _core.Merge(schema, drop_gaps)
    out_schema = pa.schema(m.output_schema())

    def run() -> Iterator[pa.RecordBatch]:
        for b in batches:
            yield from pa.table(m.push(pa.Table.from_batches([b]))).to_batches()
        yield from pa.table(m.finish()).to_batches()

    if stream:
        return pa.RecordBatchReader.from_batches(out_schema, run())
    return pa.Table.from_batches(list(run()), schema=out_schema)


def events(
    data: TableLike,
    *,
    position: Literal["five_prime", "three_prime", "midpoint", "span"],
    start_shift: SupportsIndex = 0,
    end_shift: SupportsIndex = 0,
    weight: str | None = None,
    spliced: bool = False,
    stranded: bool | None = None,
) -> pa.Table:
    """Derive members from alignment records, to pass to :func:`rasterize`.

    Parameters
    ----------
    data : table-like
        The records, such as a BAM file's, with ``chrom``, ``start`` and
        ``end``. Other columns are used when present. A record's strand is
        its ``strand``, or else bit ``0x10`` of its ``flags``, and a record
        whose ``flags`` mark it unmapped gives no members. ``"span"`` follows
        the ``cigar``, and without one takes the record's whole extent.
        ``"midpoint"`` needs ``template_length``.
    position : {"five_prime", "three_prime", "midpoint", "span"}
        Which part of each record is a member. ``"five_prime"`` and
        ``"three_prime"`` give one base at that end of the read, by its
        strand. ``"midpoint"`` gives the middle base of the fragment, from
        the template length, once per pair. ``"span"`` gives the reference
        bases the record covers, one member per segment.
    start_shift, end_shift : int, optional [default: 0]
        Bases added to each record's start and end before its end is
        taken, under ``"five_prime"`` and ``"three_prime"`` only. For
        example, the shifts of a transposase insertion site.
    weight : str, optional
        An expression that gives each record's weight as a number, such as
        a column name. The output then has a ``weight`` column of type
        ``float64``. A record whose weight is null gives no members, and so
        does a record whose weight is a string. See *Expressions* in
        :mod:`oxbow.kernel` for the expression language.
    spliced : bool, optional [default: False]
        Under ``"span"``, whether to leave out the skipped regions (``N`` in
        the CIGAR), such as introns. A record with one is an error unless
        this is set.
    stranded : bool, optional
        Whether the output has a ``strand`` column. By default, it does,
        except under ``"midpoint"``, which is always unstranded.

    Returns
    -------
    pyarrow.Table
        One row per member, with ``chrom``, ``start``, ``end``, and
        ``strand`` and ``weight`` when asked for. Unmapped records give no
        members.

    Raises
    ------
    ValueError
        If ``position`` has an unknown value. If the input lacks ``chrom``,
        ``start`` or ``end``. If a record's CIGAR has a skipped region
        (``N``) under ``"span"`` and ``spliced`` is not set. If ``position``
        is ``"midpoint"`` and the input has no ``template_length`` column.
        If ``stranded`` is True under ``"midpoint"``. If ``weight`` does not parse, names a
        column that the input lacks, reads a column of a type that
        expressions do not support, or applies an operator to values it
        does not take.
    TypeError
        If ``data`` cannot be read as a table.

    Examples
    --------
    Depth on the ``+`` strand, from the reads' spans::

        members = ox.events(reads, position="span", spliced=True)
        plus = ox.filter(members, "strand == '+'")
        depth = ox.rasterize(
            plus, grid=ox.disjoin(plus, contigs=bam.contigs),
            aggregates="count",
        )

    The 5' end of each read, weighted by its mapping quality. The read
    without a mapping quality gives no member:

    >>> import pyarrow as pa
    >>> import oxbow as ox
    >>> reads = pa.table({
    ...     "chrom": ["chr1", "chr1", "chr1"],
    ...     "start": [100, 200, 300],
    ...     "end": [150, 250, 350],
    ...     "flags": [0, 16, 0],
    ...     "mapping_quality": [60, 30, None],
    ... })
    >>> members = ox.events(
    ...     reads, position="five_prime", weight="mapping_quality / 60"
    ... )
    >>> members.select(["start", "strand", "weight"]).to_pylist()
    [{'start': 100, 'strand': '+', 'weight': 1.0}, {'start': 249, 'strand': '-', 'weight': 0.5}]
    """
    request = {
        "position": position,
        "start_shift": int(start_shift),
        "end_shift": int(end_shift),
        "weight": weight,
        "spliced": bool(spliced),
        "stranded": stranded,
    }
    return pa.table(_core.events(_as_table(data), json.dumps(request)))


def filter(data: TableLike, expr: str) -> pa.Table:
    """Keep the rows for which an expression is true.

    The expression is a condition over the input's columns. A row is kept
    when the condition is true for it, and dropped when it is false or
    null. See *Expressions* in :mod:`oxbow.kernel` for the expression
    language, including how a result that is not a bool counts.

    Parameters
    ----------
    data : table-like
        The input.
    expr : str
        The condition, such as ``"mapping_quality >= 30"``.

    Returns
    -------
    pyarrow.Table
        The rows of the input for which ``expr`` is true, with all its
        columns.

    Raises
    ------
    ValueError
        If ``expr`` does not parse, names a column that the input lacks,
        reads a column of a type that expressions do not support, such as a
        list, or applies an operator to values it does not take, such as
        adding a number to a string.
    TypeError
        If ``data`` cannot be read as a table.

    Examples
    --------
    >>> import pyarrow as pa
    >>> import oxbow as ox
    >>> reads = pa.table({
    ...     "chrom": ["chr1", "chr1", "chr2"],
    ...     "flags": [0, 4, 16],
    ...     "mapping_quality": [60, 0, 30],
    ... })

    The mapped reads. The bitwise ``&`` binds tighter than ``==``:

    >>> ox.filter(reads, "flags & 4 == 0").column("flags").to_pylist()
    [0, 16]

    The reads on ``chr1`` with a mapping quality of 30 or more:

    >>> ox.filter(reads, "mapping_quality >= 30 and chrom == 'chr1'").to_pydict()
    {'chrom': ['chr1'], 'flags': [0], 'mapping_quality': [60]}
    """
    return pa.table(_core.filter(_as_table(data), expr))


def with_column(data: TableLike, name: str, expr: str) -> pa.Table:
    """Add a column computed by an expression.

    For example, a weight to sum in :func:`rasterize`, or a derived value
    column for :func:`resample`. The expression gives a number for each
    row, and the new column has type ``float64``. A bool gives 1.0 or 0.0,
    and a string or a null gives null. See *Expressions* in
    :mod:`oxbow.kernel` for the expression language.

    Parameters
    ----------
    data : table-like
        The input.
    name : str
        The name of the new column. If the input has a column of this name,
        the new column replaces it, in the same position.
    expr : str
        The expression, such as ``"end - start"``.

    Returns
    -------
    pyarrow.Table
        The input with the new column added after its other columns, or in
        place of the column of that name. The input's schema metadata is
        kept.

    Raises
    ------
    ValueError
        If ``expr`` does not parse, names a column that the input lacks,
        reads a column of a type that expressions do not support, such as a
        list, or applies an operator to values it does not take, such as
        adding a number to a string.
    TypeError
        If ``data`` cannot be read as a table.

    Examples
    --------
    >>> import pyarrow as pa
    >>> import oxbow as ox
    >>> features = pa.table({
    ...     "chrom": ["chr1", "chr1"],
    ...     "start": [0, 10],
    ...     "end": [5, 30],
    ...     "score": [4, None],
    ... })
    >>> t = ox.with_column(features, "length", "end - start")
    >>> t.column("length").to_pylist()
    [5.0, 20.0]

    ``/`` divides as floating point, and a null operand gives null:

    >>> t = ox.with_column(features, "density", "score / (end - start)")
    >>> t.column("density").to_pylist()
    [0.8, None]

    A name the input has replaces that column. The expression reads the
    input, so it can read the column it replaces:

    >>> t = ox.with_column(features, "start", "start + 1")
    >>> t.column_names
    ['chrom', 'start', 'end', 'score']
    >>> t.column("start").to_pylist()
    [1.0, 11.0]
    """
    return pa.table(_core.with_column(_as_table(data), name, expr))
