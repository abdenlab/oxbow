"""A function of no arguments that opens the file, wrapped in
oxbow.io.Opener: each thread reads through its own handle."""

import pickle
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
from _arrow import assert_same_rows

import oxbow as ox
from oxbow import io as oxio

FIXTURES = Path(__file__).resolve().parents[3] / "fixtures"


def open_bam():
    return open(FIXTURES / "partition" / "multi.bam", "rb")


def test_an_opener_reads_like_the_path(fixtures):
    bam = ox.BamFile(
        oxio.Opener(lambda: open(fixtures / "sample.bam", "rb")),  # noqa: SIM115
        index=fixtures / "sample.bam.bai",
    )
    assert_same_rows(bam.read(), ox.BamFile(fixtures / "sample.bam").read())


def test_a_function_must_be_wrapped(fixtures):
    """A bare function is not a source: an opener and a range function
    cannot be told apart without guessing from the signature."""
    data = (fixtures / "sample.bam").read_bytes()
    # Each source is wrong on purpose: the test checks its error.
    with pytest.raises(TypeError, match="oxbow.io.Opener"):
        ox.BamFile(lambda: open(fixtures / "sample.bam", "rb"))  # noqa: SIM115  # pyright: ignore[reportArgumentType]
    with pytest.raises(TypeError, match="oxbow.io.RangeFunction"):
        ox.BamFile(lambda start, end: data[start:end])  # pyright: ignore[reportArgumentType]
    # An opener gives a file object, not a path.
    with pytest.raises(TypeError, match="pass the path itself"):
        ox.BamFile(oxio.Opener(lambda: str(fixtures / "sample.bam"))).read()  # pyright: ignore[reportArgumentType]


def test_each_thread_opens_its_own_handle(fixtures):
    opened = []
    lock = threading.Lock()

    def opener():
        f = open_bam()
        with lock:
            opened.append((threading.get_ident(), f))
        return f

    bam = ox.BamFile(
        oxio.Opener(opener), index=fixtures / "partition" / "multi.bam.bai"
    )
    src = bam.with_partitions(8)
    parts = [src.partition(i) for i in range(src.num_partitions)]
    with ThreadPoolExecutor(4) as pool:
        counts = list(pool.map(lambda p: p.read().num_rows, parts))
    assert (
        sum(counts) == ox.BamFile(fixtures / "partition" / "multi.bam").read().num_rows
    )
    threads = [t for t, _ in opened]
    assert len(threads) == len(set(threads)), "one handle per thread"
    source = bam.source
    assert isinstance(source, oxio.Opener)
    source.close()
    assert all(f.closed for _, f in opened)


def test_an_opener_pickles_when_its_function_does():
    bam = ox.BamFile(
        oxio.Opener(open_bam), index=FIXTURES / "partition" / "multi.bam.bai"
    )
    copy = pickle.loads(pickle.dumps(bam))
    assert copy.with_regions("c3").read().equals(bam.with_regions("c3").read())
    # The standard pickler cannot pickle a lambda.
    with pytest.raises((pickle.PicklingError, AttributeError, TypeError)):
        pickle.dumps(
            ox.BamFile(
                oxio.Opener(lambda: open_bam()),
                index=FIXTURES / "partition" / "multi.bam.bai",
            )
        )
