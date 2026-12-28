"""How errors cross the boundary between Python and the core: failures of a
byte source, corrupt data, short answers from a source, interrupts,
companion sources and out-of-range indices."""

import gzip
import re
import threading
from collections.abc import Callable
from typing import Any

import pytest
from _arrow import assert_same_rows
from _catalog import CASES, ids

import oxbow as ox
from oxbow import io as oxio

MAX_CALLS = 100


class FaultySource(oxio.LocalFile):
    """A local file whose ``read_ranges`` fails on demand.

    ``fault`` is None to read normally, an exception to raise,
    ``"short"`` to return one buffer fewer than the ranges asked for,
    ``"extra"`` to return one buffer more, ``"half"`` to return the first
    half of each range's bytes, ``"long"`` to return each range's bytes
    and 100 bytes more, or ``"over"`` to return one byte more than each
    range's length, whatever the file holds.
    ``wrap`` turns each buffer into another buffer type, such as a
    ``memoryview`` or obstore's ``Bytes``, before it is returned.
    Calls are counted, and a source asked more than ``MAX_CALLS`` times
    raises, so that a driver that keeps asking cannot hang the test.
    """

    fault: BaseException | str | None = None

    def __init__(self, path, **knobs):
        super().__init__(path, **knobs)
        self.calls = 0
        self.wrap: Callable[[bytes], Any] | None = None

    def read_ranges(self, ranges):
        got = self._read(ranges)
        return got if self.wrap is None else [self.wrap(b) for b in got]

    def _read(self, ranges):
        if self.fault is None:
            return super().read_ranges(ranges)
        self.calls += 1
        if self.calls > MAX_CALLS:
            raise RuntimeError(f"read_ranges called more than {MAX_CALLS} times")
        if self.fault == "short":
            return super().read_ranges(ranges[:-1])
        if self.fault == "extra":
            return [*super().read_ranges(ranges), b""]
        if self.fault == "half":
            return [b[: len(b) // 2] for b in super().read_ranges(ranges)]
        if self.fault == "long":
            return [b + bytes(100) for b in super().read_ranges(ranges)]
        if self.fault == "over":
            got = super().read_ranges(ranges)
            return [b + bytes(e - s + 1 - len(b)) for b, (s, e) in zip(got, ranges)]
        assert isinstance(self.fault, BaseException)
        raise self.fault


def faulty(fixtures, case, fault, wrap=None):
    """The case's reader over a ``FaultySource``, opened normally, which
    fails from then on."""
    source = FaultySource(fixtures / case.path)
    source.wrap = wrap
    reader = case.make(fixtures, source=source)
    source.fault = fault
    return reader, source


def _obstore_bytes(b):
    obstore = pytest.importorskip("obstore")
    return obstore.Bytes(bytes(b))


# The buffer types that a source may return.
WRAPS = {"bytes": None, "memoryview": memoryview, "obstore": _obstore_bytes}


BAM = next(c for c in CASES if c.id == "bam")
PARTITIONED = [c for c in CASES if c.partitions]
BIGWIG = next(c for c in CASES if c.id == "multi-bw")
SHORT = r"read_ranges returned (\d+) blocks for (\d+) ranges"
# The message for a buffer of the wrong length, on every path. The file's
# size is named only when the range runs past the end of the file (O2).
LENGTH = r"read_ranges returned \d+ bytes for the range \[\d+, \d+\)( of a file of \d+ bytes)?"
# The same message, with its parts as groups.
LENGTH_PARTS = (
    r"read_ranges returned (\d+) bytes for the range \[(\d+), (\d+)\)"
    r"(?: of a file of (\d+) bytes)?"
)


def check_short(message):
    m = re.search(SHORT, message)
    assert m, message
    got, asked = map(int, m.groups())
    assert got == asked - 1


# I/O failures


@pytest.mark.parametrize("error", [PermissionError, ConnectionResetError])
def test_an_io_failure_while_planning_keeps_its_type(fixtures, error):
    bw, _ = faulty(fixtures, BIGWIG, error("refused"))
    with pytest.raises(error, match="refused"):
        bw.with_regions(BIGWIG.region).with_partitions(4).partition(0)


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_an_io_failure_while_scanning_is_an_oserror(fixtures, case):
    reader, _ = faulty(fixtures, case, PermissionError("refused"))
    with pytest.raises(OSError, match="refused"):
        list(reader.scan())


def _to_polars(reader):
    pytest.importorskip("polars")
    return reader.to_polars()


def _to_polars_lazy(reader):
    pytest.importorskip("polars")
    return reader.to_polars(lazy=True).collect()


def _to_polars_threads(reader):
    pytest.importorskip("polars")
    return reader.to_polars(lazy=True, threads=4).collect()


def _to_pandas(reader):
    pytest.importorskip("pandas")
    return reader.to_pandas()


@pytest.mark.parametrize("error", [PermissionError, ConnectionResetError])
@pytest.mark.parametrize(
    "consume",
    [
        lambda r: r.read(),
        lambda r: r.scan().read_all(),
        _to_polars,
        _to_polars_lazy,
        _to_pandas,
    ],
    ids=["read", "scan", "to_polars", "to_polars-lazy", "to_pandas"],
)
def test_an_io_failure_while_reading_is_an_oserror(fixtures, consume, error):
    reader, _ = faulty(fixtures, BAM, error("refused"))
    with pytest.raises(OSError, match="refused"):
        consume(reader)


class _RaisingFunction:
    """The function of an ``oxio.RangeFunction`` that fails on demand."""

    def __init__(self, data):
        self.data = data
        self.fault = None

    def __call__(self, start, end):
        if self.fault is not None:
            raise self.fault
        return self.data[start:end]


class _DuckSource:
    """A source that is not a ``Source`` subclass: only ``read_ranges`` and
    ``size``."""

    def __init__(self, data):
        self.data = data
        self.size = len(data)
        self.fault = None

    def read_ranges(self, ranges):
        if self.fault is not None:
            raise self.fault
        return [self.data[s:e] for s, e in ranges]


def _faulty_function(fixtures, fault):
    fn = _RaisingFunction((fixtures / BAM.path).read_bytes())
    reader = BAM.make(fixtures, source=oxio.RangeFunction(fn, size=len(fn.data)))
    fn.fault = fault
    return reader


def _faulty_duck(fixtures, fault):
    duck = _DuckSource((fixtures / BAM.path).read_bytes())
    reader = BAM.make(fixtures, source=duck)
    duck.fault = fault
    return reader


@pytest.mark.parametrize(
    "make",
    [
        lambda fixtures, fault: faulty(fixtures, BAM, fault)[0],
        _faulty_function,
        _faulty_duck,
    ],
    ids=["Source", "RangeFunction", "duck"],
)
@pytest.mark.parametrize(
    "consume",
    [lambda r: r.read(), lambda r: list(r.scan()), _to_polars_threads],
    ids=["read", "scan", "to_polars-threads"],
)
def test_a_source_error_keeps_its_type_and_message(fixtures, make, consume):
    # Section 7 asks for OSError. A scan read in Python gives more: the
    # exception that the source raised, with its own message.
    reader = make(fixtures, PermissionError("refused"))
    with pytest.raises(PermissionError) as info:
        consume(reader)
    assert type(info.value) is PermissionError
    assert str(info.value) == "refused"


@pytest.mark.parametrize(
    "consume",
    [lambda r: r.read(), lambda r: r.scan().read_all(), _to_polars],
    ids=["read", "scan", "to_polars"],
)
@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_a_source_error_keeps_its_type_in_every_format(fixtures, case, consume):
    reader, _ = faulty(fixtures, case, PermissionError("refused"))
    with pytest.raises(PermissionError) as info:
        consume(reader)
    assert type(info.value) is PermissionError
    assert str(info.value) == "refused"


def test_a_failing_cram_reference_keeps_its_type(fixtures):
    # The reference is read while the records are decoded, through its own
    # source.
    ref = fixtures / "cram" / "ref.fa"
    for consume in [
        lambda r: r.read(),
        lambda r: r.scan().read_all(),
        _to_polars,
    ]:
        source = FaultySource(ref)
        cram = ox.CramFile(
            fixtures / "cram" / "reads.cram",
            reference=source,
            reference_index=ref.with_name("ref.fa.fai"),
        )
        source.fault = PermissionError("refused")
        with pytest.raises(PermissionError, match="^refused$"):
            consume(cram)
        assert source.calls > 0


def test_a_scan_exported_as_a_stream_reports_an_oserror(fixtures):
    # Through the Arrow C stream, the error is an errno and a message: pyarrow
    # maps an OSError to EIO, and back to OSError on the other side.
    pa = pytest.importorskip("pyarrow")
    reader, _ = faulty(fixtures, BAM, PermissionError("refused"))
    with pytest.raises(OSError, match="refused"):
        pa.RecordBatchReader.from_stream(reader.scan()).read_all()


def test_a_scan_exported_as_a_stream_reports_an_interrupt_by_message(fixtures):
    """Through the Arrow C stream, which carries only an error code and a
    message, an interrupt arrives as ArrowInvalid (contract section 7)."""
    pa = pytest.importorskip("pyarrow")
    reader, _ = faulty(fixtures, BAM, KeyboardInterrupt("stop"))
    with pytest.raises(pa.ArrowInvalid, match="stop"):
        pa.RecordBatchReader.from_stream(reader.scan()).read_all()


# Corrupt data


def _sam_with_bad_pos(fixtures):
    lines = gzip.decompress((fixtures / "sample.sam.gz").read_bytes()).decode()
    lines = lines.splitlines()
    header = [line for line in lines if line.startswith("@")]
    records = [line for line in lines if not line.startswith("@")]
    fields = records[0].split("\t")
    fields[3] = "xyz"
    text = "\n".join([*header, *records[:3], "\t".join(fields)]) + "\n"
    return ox.SamFile(text.encode())


def _vcf_with_bad_pos(fixtures):
    lines = gzip.decompress((fixtures / "sample.vcf.gz").read_bytes()).decode()
    lines = lines.splitlines()
    header = [line for line in lines if line.startswith("#")]
    records = [line for line in lines if not line.startswith("#")]
    fields = records[0].split("\t")
    fields[1] = "abc"
    text = "\n".join([*header, *records[:3], "\t".join(fields)]) + "\n"
    return ox.VcfFile(text.encode())


def _fastq_with_bad_qualities(fixtures):
    return ox.FastqFile(fixtures / "sample.fastq", quality_offset=64)


@pytest.mark.parametrize(
    "make",
    [_fastq_with_bad_qualities, _sam_with_bad_pos, _vcf_with_bad_pos],
    ids=["fastq-quality", "sam-pos", "vcf-pos"],
)
@pytest.mark.parametrize(
    "consume",
    [lambda r: r.read(), lambda r: list(r.scan()), _to_polars_lazy],
    ids=["read", "scan", "to_polars-lazy"],
)
def test_corrupt_data_while_scanning_is_a_valueerror(fixtures, make, consume):
    # A decoder reports some bad bytes as an I/O error. The bytes came from
    # the source, so the failure is corrupt data: ValueError, not OSError.
    reader = make(fixtures)
    with pytest.raises(ValueError) as info:
        consume(reader)
    assert not isinstance(info.value, OSError)


# Short answers


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_a_short_answer_while_scanning_is_reported(fixtures, case):
    reader, source = faulty(fixtures, case, "short")
    with pytest.raises(ValueError) as info:
        reader.read()
    check_short(str(info.value))
    assert source.calls == 1


def _plan(reader, case):
    """Plan the reader's partitions, over the case's region when it has an
    index for regions, and make the first."""
    if case.regions and case.indexed:
        reader = reader.with_regions(case.region)
    return reader.with_partitions(4).partition(0)


@pytest.mark.parametrize("case", PARTITIONED, ids=ids(PARTITIONED))
def test_a_short_answer_while_planning_is_reported(fixtures, case):
    reader, source = faulty(fixtures, case, "short")
    if not case.path.endswith((".bw", ".bb")):
        # Only bigWig and bigBed read while they plan: their index is in
        # the file, and planning reads its nodes. A format that starts to
        # read here fails this branch and needs the check below.
        _plan(reader, case)
        assert source.calls == 0
        return
    with pytest.raises(ValueError) as info:
        _plan(reader, case)
    check_short(str(info.value))
    assert source.calls == 1


def test_a_short_answer_while_planning_a_polars_predicate_is_reported(fixtures):
    # The locus predicate becomes a union that the Polars plugin plans
    # through the binding's plan driver, which fetches R-tree nodes.
    pl = pytest.importorskip("polars")
    bw, source = faulty(fixtures, BIGWIG, "short")
    chrom = bw.contigs[0][0]
    frame = bw.to_polars(lazy=True, threads=1).filter(pl.col("chrom") == chrom)
    with pytest.raises(ValueError) as info:
        frame.collect()
    check_short(str(info.value))
    assert source.calls == 1


def _case(id):
    return next(c for c in CASES if c.id == id)


def _region_read(reader, case):
    return reader.with_regions(case.region).read()


def _sequence(reader, case):
    chrom, start, end = case.region
    return reader.sequence((chrom, start, end))


HALF = [
    ("bam", lambda r, c: r.read()),
    ("bam", _region_read),
    ("vcf", lambda r, c: r.read()),
    ("vcf", _region_read),
    # Without the binding's check, the core reported "the file ends at
    # byte" here, and before that asked again without end.
    ("multi-bw", lambda r, c: r.read()),
    # Without the check, this one gave the right 98 rows by chance.
    ("multi-bw", _region_read),
    ("fastq", lambda r, c: r.read()),
    ("fasta", lambda r, c: r.read()),
    # The first half of the aligned block holds these 10 bases, so without
    # the check this one gave the right sequence.
    ("fasta", _sequence),
]


HALF_IDS = [
    "bam-read",
    "bam-region",
    "vcf-read",
    "vcf-region",
    "bigwig-read",
    "bigwig-region",
    "fastq-read",
    "fasta-read",
    "fasta-sequence",
]


@pytest.mark.parametrize("id, call", HALF, ids=HALF_IDS)
def test_a_short_answer_in_bytes_is_reported(fixtures, id, call):
    case = _case(id)
    reader, _ = faulty(fixtures, case, "half")
    # The call cap's own message does not contain "read_ranges returned", so
    # a read that keeps asking fails this test rather than passing it.
    with pytest.raises(ValueError, match="read_ranges returned"):
        call(reader, case)


@pytest.mark.parametrize("id, call", HALF, ids=HALF_IDS)
def test_a_long_answer_in_bytes_is_reported(fixtures, id, call):
    # Bytes past the range would be added where they do not belong.
    case = _case(id)
    reader, source = faulty(fixtures, case, "long")
    with pytest.raises(ValueError, match=LENGTH):
        call(reader, case)
    assert source.calls == 1


OPENED = ["bam", "vcf", "bigwig", "fastq", "fasta"]
FAULTS = {
    "half": LENGTH,
    "long": LENGTH,
    # The opening path checked neither count.
    "short": r"read_ranges returned (\d+) blocks for (\d+) ranges",
    "extra": r"read_ranges returned (\d+) blocks for (\d+) ranges",
}


@pytest.mark.parametrize("fault", list(FAULTS))
@pytest.mark.parametrize("id", OPENED)
def test_a_wrong_answer_while_opening_is_reported(fixtures, id, fault):
    case = _case(id)
    source = FaultySource(fixtures / case.path)
    source.fault = fault
    with pytest.raises(ValueError, match=FAULTS[fault]) as info:
        case.make(fixtures, source=source)
    m = re.search(SHORT, str(info.value))
    if m is not None:
        got, asked = map(int, m.groups())
        assert got == asked + (1 if fault == "extra" else -1)
    assert source.calls == 1


@pytest.mark.parametrize("wrap", list(WRAPS))
def test_the_opening_and_the_scan_give_the_same_message(fixtures, wrap):
    # The opening path (io._read_checked) and the scan path (the binding's
    # fetch) apply one rule with one message.
    def message(make):
        with pytest.raises(ValueError) as info:
            make()
        return str(info.value)

    source = FaultySource(fixtures / BAM.path)
    source.wrap = WRAPS[wrap]
    source.fault = "long"
    opening = message(lambda: BAM.make(fixtures, source=source))
    reader, _ = faulty(fixtures, BAM, "long", WRAPS[wrap])
    scan = message(reader.read)
    for text in (opening, scan):
        assert re.fullmatch(LENGTH, text), text
    m = re.fullmatch(LENGTH_PARTS, opening)
    assert m is not None
    got, start, end, named = m.groups()
    got, start, end = int(got), int(start), int(end)
    # The range asked for, not the range clipped to the end of the file,
    # and then the file's size, since the range runs past it.
    size = (fixtures / BAM.path).stat().st_size
    assert end > size and got == size - start + 100
    assert named is not None and int(named) == size


def _length_message(make):
    with pytest.raises(ValueError, match=LENGTH) as info:
        make()
    m = re.fullmatch(LENGTH_PARTS, str(info.value))
    assert m is not None, str(info.value)
    _, _, end, named = m.groups()
    return int(end), named


@pytest.mark.parametrize("wrap", list(WRAPS))
@pytest.mark.parametrize("fault", ["half", "long"])
def test_the_length_message_names_the_size_only_past_the_end(fixtures, fault, wrap):
    # past the end of the file the right length is less than the
    # range's, so the message names the file's size; inside the file it
    # does not. The opening of a small file asks past its end
    # (io._read_checked). The scans clip their ranges to the size, so the
    # binding's fetch sees a range that ends at the end of the file, or
    # inside it, and names no size.
    small = BAM
    size = (fixtures / small.path).stat().st_size
    source = FaultySource(fixtures / small.path)
    source.wrap = WRAPS[wrap]
    source.fault = fault
    end, named = _length_message(lambda: small.make(fixtures, source=source))
    assert end > size and named == str(size)
    # A whole read's last range ends at the end of the file, not past it.
    reader, _ = faulty(fixtures, small, fault, WRAPS[wrap])
    end, named = _length_message(reader.read)
    assert end == size and named is None

    big = _case("multi-bam")
    size = (fixtures / big.path).stat().st_size
    reader, _ = faulty(fixtures, big, fault, WRAPS[wrap])
    end, named = _length_message(lambda: reader.with_regions(big.region).read())
    assert end <= size and named is None


@pytest.mark.parametrize("wrap", [bytes, memoryview])
@pytest.mark.parametrize(
    ("spans", "size", "suffix"),
    [
        ([(0, 10)], 100, ""),
        ([(90, 100)], 100, ""),
        ([(90, 110)], 100, " of a file of 100 bytes"),
        ([(0, 10)], None, ""),
    ],
)
def test_the_opening_check_names_the_size_only_past_the_end(spans, size, suffix, wrap):
    class Long(oxio.Source):
        def read_ranges(self, ranges):
            return [wrap(bytes(e - s + 1)) for s, e in ranges]

    (start, end) = spans[0]
    with pytest.raises(ValueError) as info:
        oxio._read_checked(Long(), spans, size)
    assert str(info.value) == (
        f"read_ranges returned {end - start + 1} bytes for the range "
        f"[{start}, {end}){suffix}"
    )


NOT_BYTES = (
    r"read_ranges returned a \w+ for the range \[\d+, \d+\), not a buffer of bytes"
)


def _not_bytes(kind):
    """A function that turns a buffer into an answer of ``kind`` that is not
    a buffer of bytes."""
    if kind == "int":
        return len
    if kind == "str":
        return lambda b: bytes(b).decode("latin-1")
    if kind == "uint32":
        # A memoryview of format I, padded to whole items.
        return lambda b: memoryview(bytes(b) + bytes(-len(b) % 4)).cast("I")
    assert kind == "int8"
    return lambda b: memoryview(bytes(b)).cast("b")


@pytest.mark.parametrize("kind", ["int", "str", "uint32", "int8"])
def test_an_answer_that_is_not_a_buffer_of_bytes_is_a_value_error(fixtures, kind):
    # The opening path and the scan path refuse it with one
    # message, as contract section 7 requires.
    source = FaultySource(fixtures / BAM.path)
    source.wrap = _not_bytes(kind)
    with pytest.raises(ValueError, match=NOT_BYTES) as opening:
        BAM.make(fixtures, source=source)
    reader, src = faulty(fixtures, BAM, None)
    src.wrap = _not_bytes(kind)
    with pytest.raises(ValueError, match=NOT_BYTES) as scan:
        reader.read()
    name = re.search(r"returned a (\w+)", str(opening.value))
    assert name is not None
    assert name.group(1) in str(scan.value)


def test_a_numpy_uint8_array_is_a_buffer_of_bytes(fixtures):
    np = pytest.importorskip("numpy")
    source = FaultySource(fixtures / BAM.path)
    source.wrap = lambda b: np.frombuffer(bytes(b), dtype=np.uint8)
    reader = BAM.make(fixtures, source=source)
    assert_same_rows(reader.read(), BAM.make(fixtures).read())


@pytest.mark.parametrize("fault", ["half", "long"])
def test_a_wrong_length_while_planning_a_polars_predicate_is_reported(fixtures, fault):
    # The binding's plan driver checks lengths too: the plan options carry
    # the file's size.
    pl = pytest.importorskip("polars")
    bw, source = faulty(fixtures, BIGWIG, fault)
    chrom = bw.contigs[0][0]
    frame = bw.to_polars(lazy=True, threads=1).filter(pl.col("chrom") == chrom)
    with pytest.raises(ValueError, match=LENGTH):
        frame.collect()
    assert source.calls == 1


@pytest.mark.parametrize("fault", ["half", "long"])
def test_a_wrong_length_while_planning_is_reported(fixtures, fault):
    reader, source = faulty(fixtures, BIGWIG, fault)
    with pytest.raises(ValueError, match=LENGTH):
        _plan(reader, BIGWIG)
    assert source.calls == 1


class _NoSizeFaultySource(FaultySource):
    """A ``FaultySource`` that does not report the file's size, so that a
    short answer is taken as the end of the file."""

    @property
    def size(self) -> int | None:  # pyright: ignore[reportIncompatibleMethodOverride]
        return None


# Calls on readers of R-trees that span more than one request, so that a
# short answer falls inside the walk.
WALK_HALF = [
    ("multi-bw", lambda r: r.read()),
    ("multi-bb", lambda r: r.read()),
    ("multi-bw", lambda r: r.zoom(0).read()),
]


@pytest.mark.parametrize(
    "make", [FaultySource, _NoSizeFaultySource], ids=["size", "no-size"]
)
@pytest.mark.parametrize(
    "id, call", WALK_HALF, ids=["bigwig-read", "bigbed-read", "bigwig-zoom-read"]
)
def test_a_walk_past_a_short_answer_is_reported(fixtures, make, id, call):
    # The R-tree walk asked for the same node again without end.
    # The core error is a ValueError like any other, so match its message.
    # With a size, the binding refuses the first short answer
    # before the core sees it; without one, the short answer is the end of
    # the file, and the core's walk refuses to read past it.
    case = _case(id)
    source = make(fixtures / case.path)
    reader = case.make(fixtures, source=source)
    source.fault = "half"
    expected = (
        "read_ranges returned" if source.size is not None else "the file ends at byte"
    )
    with pytest.raises(ValueError, match=expected):
        call(reader)
    assert source.calls < MAX_CALLS


NO_SIZE = ["bam", "vcf", "fastq", "multi-bw"]


@pytest.mark.parametrize("id", NO_SIZE)
def test_a_source_without_a_size_may_answer_short_at_the_end(fixtures, id):
    # A guard, not a test of a fix: without a size, a short answer is the
    # end of the file, and the length check must not refuse it. A whole
    # read asks past the end of these files.
    case = _case(id)
    source = _NoSizeFaultySource(fixtures / case.path)
    assert source.size is None
    assert_same_rows(
        case.make(fixtures, source=source).read(), case.make(fixtures).read()
    )


@pytest.mark.parametrize("id", NO_SIZE)
def test_a_source_without_a_size_may_not_answer_long(fixtures, id):
    # Without a size, a buffer is too long only when it holds more bytes
    # than its range: a range that runs past the end of the file and is
    # answered with more bytes than the file holds, but no more than the
    # range's length, looks like a short answer at the end (O1).
    case = _case(id)
    source = _NoSizeFaultySource(fixtures / case.path)
    reader = case.make(fixtures, source=source)
    source.fault = "over"
    with pytest.raises(ValueError, match=LENGTH):
        reader.read()
    assert source.calls == 1


@pytest.mark.parametrize("fault", ["over", "extra", "short"])
def test_a_source_without_a_size_is_checked_while_opening(fixtures, fault):
    source = _NoSizeFaultySource(fixtures / BAM.path)
    source.fault = fault
    with pytest.raises(ValueError, match="read_ranges returned"):
        BAM.make(fixtures, source=source)


# Interrupts


def test_an_interrupt_while_scanning_propagates(fixtures):
    fault = KeyboardInterrupt()
    reader, _ = faulty(fixtures, BAM, fault)
    caught = None
    try:
        list(reader.scan())
    except BaseException as e:  # noqa: BLE001
        caught = e
    # Re-raised unchanged: the same object that read_ranges raised.
    assert caught is fault, repr(caught)


class _LateFault(oxio.LocalFile):
    """A local file whose ``read_ranges`` raises ``fault`` from its
    ``after``-th call on."""

    def __init__(self, path, fault, after):
        super().__init__(path)
        self.fault = fault
        self.after = after
        self.calls = 0

    def read_ranges(self, ranges):
        self.calls += 1
        if self.calls >= self.after:
            raise self.fault
        return super().read_ranges(ranges)


@pytest.mark.parametrize("threads", [None, 4], ids=["read", "to_polars-threads"])
def test_an_interrupt_while_reading_propagates(fixtures, monkeypatch, threads):
    multi = fixtures / "partition" / "multi.bam"
    fault = KeyboardInterrupt()
    source = _LateFault(multi, fault, after=10**9)
    bam = ox.BamFile(source, index=multi.with_name("multi.bam.bai"))
    # The first read of the scan fails; with threads, a later one, once
    # several pieces are being read.
    source.after = source.calls + (1 if threads is None else 6)
    caught = None
    try:
        if threads is None:
            bam.read()
        else:
            pytest.importorskip("polars")
            import oxbow._polars as plugin

            # Small pieces, so that the read runs on several threads.
            monkeypatch.setattr(plugin, "PARTITION_BYTES", 4 << 10)
            bam.to_polars(lazy=True, threads=threads).collect()
    except BaseException as e:  # noqa: BLE001
        caught = e
    assert caught is fault, repr(caught)


def test_a_scan_read_from_two_threads_is_refused(fixtures):
    # One thread holds the scan while its read_ranges waits; a second
    # thread's next() is refused rather than left to wait.
    data = (fixtures / BAM.path).read_bytes()
    entered, release = threading.Event(), threading.Event()

    def read_ranges(ranges):
        entered.set()
        release.wait(10)
        return [data[s:e] for s, e in ranges]

    bam = BAM.make(fixtures)
    scan = bam._core.scan("null", read_ranges, bam._scan_options(None))
    first = threading.Thread(target=lambda: next(scan, None))
    first.start()
    try:
        assert entered.wait(10)
        with pytest.raises(RuntimeError, match="being read"):
            next(scan)
    finally:
        release.set()
        first.join()


# Companion sources


KNOBS = {"block_size": 4096, "merge_gap": 7, "group": 3, "window": 1 << 16}


def _local(fixtures):
    return oxio.LocalFile(fixtures / "sample.bam", **KNOBS)


def _fsspec(fixtures):
    fsspec = pytest.importorskip("fsspec")
    return oxio.FsspecFile(
        fsspec.filesystem("file"), str(fixtures / "sample.bam"), **KNOBS
    )


def _obstore(fixtures):
    store = pytest.importorskip("obstore.store")
    return oxio.ObstoreFile(store.MemoryStore(), "sample.bam", **KNOBS)


class _CompanionFails(oxio.LocalFile):
    """A local file whose companions, looked for beside it, fail to read
    with ``error``."""

    def __init__(self, path, error):
        super().__init__(path)
        self.error = error
        self.asked: list[str] = []

    def at(self, name):
        self.asked.append(name)
        error = self.error

        class Failing(oxio.LocalFile):
            def read_all(self):
                raise error

        return Failing(name)


def test_a_companion_that_fails_to_read_fails_the_opening(fixtures):
    source = _CompanionFails(fixtures / "sample.bam", ConnectionResetError("reset"))
    with pytest.raises(ConnectionResetError, match="^reset$"):
        ox.BamFile(source)
    assert source.asked


def test_a_companion_that_is_refused_is_denied(fixtures):
    source = _CompanionFails(fixtures / "sample.bam", PermissionError("refused"))
    bam = ox.BamFile(source)
    assert not bam.has_index
    assert bam._facts()["companions"]["index"] == "denied"
    # Every name the format derives is tried.
    assert len(source.asked) > 1


@pytest.mark.parametrize(
    "make", [_local, _fsspec, _obstore], ids=["local", "fsspec", "obstore"]
)
def test_a_companion_keeps_the_source_settings(fixtures, make):
    source = make(fixtures)
    companion = source.at(source.name() + ".bai")
    assert type(companion) is type(source)
    assert {k: getattr(companion, k) for k in KNOBS} == KNOBS


# Indices out of range


@pytest.mark.parametrize("case", PARTITIONED, ids=ids(PARTITIONED))
def test_a_partition_out_of_range_is_an_indexerror(fixtures, case):
    reader = case.make(fixtures).with_partitions(2)
    n = reader.num_partitions
    for i in (n, -n - 1):
        with pytest.raises(IndexError):
            reader.partition(i)
    part = reader.partition(0)
    with pytest.raises(IndexError):
        part.partition(1)


@pytest.fixture(params=["sample.bw", "sample.bb"])
def bbi(fixtures, request):
    cls = ox.BigWigFile if request.param.endswith(".bw") else ox.BigBedFile
    return cls(fixtures / request.param)


@pytest.mark.parametrize("k", [lambda n: n, lambda n: -n - 1], ids=["n", "-n-1"])
def test_a_zoom_level_out_of_range_is_an_indexerror(bbi, k):
    with pytest.raises(IndexError):
        bbi.zoom(k(len(bbi.zoom_levels)))


def test_a_negative_zoom_level_counts_from_the_end(bbi):
    n = len(bbi.zoom_levels)
    assert bbi.zoom(-1).level == n - 1
    assert bbi.zoom(-1).read().equals(bbi.zoom(n - 1).read())


@pytest.mark.parametrize("value", [1.5, True], ids=["float", "bool"])
def test_an_index_that_is_not_an_int_is_a_typeerror_naming_it(fixtures, bbi, value):
    with pytest.raises(TypeError, match="level"):
        bbi.zoom(value)
    reader = BAM.make(fixtures).with_partitions(2)
    with pytest.raises(TypeError, match="^i "):
        reader.partition(value)
    with pytest.raises(TypeError, match="^i "):
        reader.partition(0).partition(value)


# Messages name the Python argument (contract section 7): no JSON
# positions, serde internals, core option names or kind prefixes.

NOISE = ("line 1 column", "untagged enum", "invalid input", "invalid data", "options:")


def _message(exc_type, call, pattern):
    with pytest.raises(exc_type, match=pattern) as e:
        call()
    text = str(e.value)
    for noise in NOISE:
        assert noise not in text, text
    return text


@pytest.mark.parametrize(
    "call, pattern",
    # The bad declarations are wrong on purpose: each checks its error.
    [
        (lambda fx: ox.BamFile(fx / "sample.bam", tags=[("NM",)]), r"^tags\[0\]"),  # pyright: ignore[reportArgumentType]
        (
            lambda fx: ox.BamFile(
                fx / "sample.bam", tags=[{"name": "NM", "type": "weird"}]
            ),
            r"^tags\[0\]",
        ),
        (
            lambda fx: ox.BamFile(
                fx / "sample.bam", tags=[("XA", "i"), {"name": "NM", "type": "bool"}]
            ),
            r"^tags\[1\]: SAM cannot hold",
        ),
        (
            lambda fx: ox.BedFile(fx / "sample.bed.gz", fields=[("x", "int")]),
            r"^fields\[0\]",
        ),
        (
            lambda fx: ox.BedFile(fx / "sample.bed.gz", bed_schema="bed99"),
            r"^bed_schema",
        ),
        (lambda fx: ox.BamFile(fx / "sample.bam", coords="02"), r"^coords"),  # pyright: ignore[reportArgumentType]
        (
            lambda fx: ox.VcfFile(fx / "sample.vcf.gz", genotype_layout="zz"),  # pyright: ignore[reportArgumentType]
            r"^genotype_layout",
        ),
    ],
    ids=[
        "tag-short",
        "tag-type",
        "tag-bool",
        "bed-field",
        "bed_schema",
        "coords",
        "genotype_layout",
    ],
)
def test_declaration_messages_name_the_argument(fixtures, call, pattern):
    _message(ValueError, lambda: call(fixtures), pattern)


READS = {"chrom": ["c1", "c1"], "start": [0, 2], "end": [5, 6], "w": [1.0, 2.0]}


def _raster(**kw):
    args = {"grid": ox.disjoin(READS, contigs=[("c1", 10)]), "aggregates": ["count"]}
    return ox.rasterize(READS, **{**args, **kw})


def test_kernel_request_messages_name_the_argument():
    # The grid is a Grid; its shape is an argument error of ox.grid.
    c = [("c1", 10)]
    shape = "^give exactly one of bins, bin_size and edges"
    _message(ValueError, lambda: ox.grid(contigs=c), shape)
    _message(ValueError, lambda: ox.grid(contigs=c, bins=2, bin_size=3), shape)
    _message(TypeError, lambda: _raster(grid=5), r"^grid must be a Grid")
    _message(TypeError, lambda: _raster(grid="disjoin"), r"^grid must be a Grid")
    _message(TypeError, lambda: _raster(grid={"bins": 2}), r"^grid must be a Grid")
    _message(TypeError, lambda: ox.grid(contigs=[("c1",)], bins=1), r"contigs")  # pyright: ignore[reportArgumentType] -- wrong on purpose
    _message(TypeError, lambda: ox.grid(contigs=[("c1", True)], bins=1), r"contigs")
    _message(TypeError, lambda: ox.grid(contigs="c1", bins=1), r"contigs")  # pyright: ignore[reportArgumentType] -- wrong on purpose
    _message(TypeError, lambda: ox.grid(contigs=c, bins=2.0), r"^bins must be an int")  # pyright: ignore[reportArgumentType] -- wrong on purpose
    _message(
        ValueError,
        lambda: ox.grid(contigs=c, bin_size=0),
        r"^bin_size must be at least 1",
    )
    _message(TypeError, lambda: _raster(aggregates=[1]), r"^aggregates\[0\]")
    _message(ValueError, lambda: _raster(aggregates=["nope"]), r"^aggregates\[0\]")
    _message(
        ValueError, lambda: _raster(aggregates=["count", "sum"]), r"^aggregates\[1\]"
    )
    _message(
        ValueError, lambda: _raster(aggregates=["count", "count"]), r"^aggregates\[1\]"
    )
    # A misspelled key is refused, not ignored.
    _message(
        ValueError,
        lambda: _raster(aggregates=[{"name": "sum", "column": "w", "As": "x"}]),
        r"^aggregates\[0\]",
    )
    _message(
        ValueError,
        lambda: _raster(aggregates=[{"column": "w"}]),
        r"^aggregates\[0\]: \{'column': 'w'\} is not an aggregate; a dict has",
    )


def test_kernel_contigs_and_aggregates_forms():
    np = pytest.importorskip("numpy")
    want = _raster()
    assert _raster(grid=ox.disjoin(READS, contigs={"c1": 10})) == want
    # A list pair and a NumPy length are taken too, though Contigs names tuples.
    assert _raster(grid=ox.disjoin(READS, contigs=[["c1", np.int64(10)]])) == want  # pyright: ignore[reportArgumentType] -- see above
    # A length of None is accepted: such a contig cannot be a zone of a grid
    # on the contigs.
    with pytest.raises(ValueError, match="no known length"):
        ox.grid(contigs=[("c1", None)], bins=1)
    pair = _raster(aggregates=[("sum", "w")])
    assert _raster(aggregates=[["sum", "w"]]) == pair


@pytest.mark.parametrize("contigs", [5, True, 1.5], ids=["int", "bool", "float"])
def test_contigs_that_are_not_pairs_name_the_argument(contigs):
    # Not "'int' object is not iterable".
    text = _message(
        TypeError,
        lambda: ox.grid(contigs=contigs, bins=1),
        r"^contigs must be \(name, length\) pairs or a mapping, not "
        + type(contigs).__name__,
    )
    assert "not iterable" not in text


def test_contigs_of_none_are_not_given():
    # A zone grid takes no contigs, and a grid without zones needs them.
    _message(
        ValueError,
        lambda: ox.grid(bins=1),  # pyright: ignore[reportCallIssue] -- wrong on purpose
        "^a grid on the contigs needs contigs",
    )
    zones = {"chrom": ["c1"], "start": [0], "end": [4]}
    g = ox.grid(zones, bins=1)
    assert _raster(grid=g).column("count").to_pylist() == [2]
    _message(
        ValueError,
        lambda: ox.grid(zones, contigs=[("c1", 10)], bins=1),  # pyright: ignore[reportArgumentType] -- wrong on purpose
        "^give zones or contigs, not both",
    )


def test_kernel_messages_name_the_python_arguments():
    # The messages name the argument and the function called.
    spliced = {
        "chrom": ["c1"],
        "start": [0],
        "end": [30],
        "cigar": [
            [{"op": "M", "len": 5}, {"op": "N", "len": 20}, {"op": "M", "len": 5}]
        ],
    }
    text = _message(
        ValueError,
        lambda: ox.events(spliced, position="span"),
        "set spliced to true to leave the skipped regions uncovered",
    )
    assert "spliced = true" not in text
    signal = {"chrom": ["c1"], "start": [0], "end": [10], "value": [1.0]}
    zones = {"chrom": ["c1"], "start": [0], "end": [5]}
    for names in [(), []]:
        text = _message(
            ValueError,
            lambda names=names: ox.slice(signal, zones, signal=names),
            "^slice needs the value columns named: give signal$",
        )
        assert "resample" not in text


def test_core_errors_have_no_kind_prefix(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    _message(ValueError, lambda: bam.read(columns=["nope"]), '^no column "nope"')
    _message(ValueError, lambda: bam.with_regions("nope"), "unknown contig")
    _message(
        ValueError,
        lambda: ox.VcfFile(fixtures / "sample.vcf.gz", samples=["nope"]),
        "nope",
    )
    # A core error inside a serde message keeps no prefix either.
    _message(
        ValueError,
        lambda: ox.BedFile(fixtures / "sample.bed.gz", fields=[("x", "int")]),
        "has no width",
    )


def test_corrupt_data_has_no_kind_prefix(tmp_path):
    # noodles reports a bad record as an I/O error; it is still bad data.
    path = tmp_path / "bad.vcf"
    path.write_text(
        "##fileformat=VCFv4.3\n##contig=<ID=1>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\tabc\t.\tA\tC\t.\t.\t.\n"
    )
    text = _message(ValueError, ox.VcfFile(path).read, "invalid digit")
    assert not text.startswith("io:"), text


@pytest.mark.parametrize(
    "call",
    # Each selection is wrong on purpose: the test checks its error.
    [
        lambda fx: ox.BamFile(fx / "sample.bam", tags="*"),  # pyright: ignore[reportArgumentType]
        lambda fx: ox.BamFile(fx / "sample.bam").with_tags("*"),  # pyright: ignore[reportArgumentType]
        lambda fx: ox.BamFile(fx / "sample.bam").with_tags({"exclude": ["NM"]}),  # pyright: ignore[reportArgumentType]
        lambda fx: ox.CramFile(fx / "cram" / "reads.cram", tags="*"),  # pyright: ignore[reportArgumentType]
        lambda fx: ox.GffFile(fx / "sample.sorted.gff.gz", attributes="*"),  # pyright: ignore[reportArgumentType]
        lambda fx: ox.GtfFile(fx / "sample.sorted.gtf.gz").with_attributes("*"),  # pyright: ignore[reportArgumentType]
    ],
    ids=["bam", "with_tags", "exclude", "cram", "gff", "with_attributes"],
)
def test_headerless_star_names_undeclared(fixtures, call):
    """SAM tags and GFF attributes have no header that declares them, so "*"
    and an exclusion select nothing; the message names undeclared=."""
    text = _message(ValueError, lambda: call(fixtures), "undeclared=")
    assert "catch-all" not in text


def test_undeclared_still_takes_star_and_exclusions(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    assert "tags_other" in bam.with_tags(False, undeclared="*").columns
    assert "tags_other" in bam.with_tags(False, undeclared={"exclude": ["NM"]}).columns


@pytest.mark.parametrize(
    "method, call",
    [
        ("sequence", lambda fa: fa.sequence(("chrA", 0, 2))),
        (
            "slices",
            lambda fa: fa.slices({"chrom": ["chrA"], "start": [0], "end": [2]}),
        ),
    ],
    ids=["sequence", "slices"],
)
def test_fasta_without_its_index_names_the_method(fixtures, method, call):
    # The message names the method called, not "slices" for both.
    fa = ox.FastaFile(fixtures / "slices.fa", index=False)
    text = _message(
        ValueError,
        lambda: call(fa),
        rf"slices\.fa has no \.fai index in use, which {method}\(\) needs$",
    )
    assert "slices need" not in text


@pytest.mark.parametrize(
    "make",
    [
        lambda fx: ox.BamFile(fx / "sample.bam"),
        lambda fx: ox.CramFile(fx / "cram" / "reads.cram"),
    ],
    ids=["bam", "cram"],
)
@pytest.mark.parametrize(
    "call",
    [
        lambda f, c: f.scan(columns=c),
        lambda f, c: f.read(columns=c),
        lambda f, c: f.to_pandas(columns=c),
        lambda f, c: f.to_polars(columns=c),
    ],
    ids=["scan", "read", "to_pandas", "to_polars"],
)
def test_columns_that_are_not_a_list_are_refused(fixtures, make, call):
    # A bare string is not read as a list of characters,
    # and a value that is not iterable names the argument.
    f = make(fixtures)
    text = _message(
        TypeError,
        lambda: call(f, "chrom"),
        re.escape("columns='chrom' is not a list of columns. Write ['chrom'] for one"),
    )
    assert 'no column "c"' not in text
    text = _message(
        TypeError,
        lambda: call(f, 5),
        "^columns must be a list of column names, not int$",
    )
    assert "not iterable" not in text
    # Bytes are refused as a string is, and each entry must be a
    # string, with the same TypeError at every entry point.
    _message(
        TypeError,
        lambda: call(f, b"chrom"),
        re.escape("columns=b'chrom' is not a list of columns."),
    )
    _message(
        TypeError,
        lambda: call(f, ["chrom", 5]),
        re.escape("columns[1] must be a column name (str), not int"),
    )
