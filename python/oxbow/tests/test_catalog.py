"""Checks that every case in the shared catalog opens, reads, and has the
flags the catalog gives it."""

import warnings

import pytest
from _arrow import assert_same_rows
from _catalog import CASES, copy_without_index, ids, select


@pytest.fixture(params=CASES, ids=ids(CASES))
def case(request):
    return request.param


def test_opens_and_reads(fixtures, case):
    reader = case.make(fixtures)
    table = reader.read()
    assert table.num_rows >= 1
    assert ({"chrom", "start", "end"} <= set(table.column_names)) == case.positional


def test_index(fixtures, case):
    for suffix in case.index_suffixes:
        assert (fixtures / (case.path + suffix)).is_file()
    reader = case.make(fixtures)
    assert reader.has_index == case.indexed


def test_region(fixtures, case):
    reader = case.make(fixtures)
    if not case.regions:
        with pytest.raises(ValueError):
            reader.with_regions("x")
        if case.region is not None:
            chrom, start, end = case.region
            assert len(reader.sequence((chrom, start, end))) == end - start
        return
    chrom, start, end = case.region
    with warnings.catch_warnings():
        # A file without an index warns that it scans the whole file.
        warnings.simplefilter("ignore")
        rows = reader.with_regions(case.region).read().to_pylist()
    assert rows
    assert all(
        r["chrom"] == chrom and r["start"] < end and r["end"] > start for r in rows
    )


def test_partitions(fixtures, case):
    reader = case.make(fixtures)
    if not case.partitions:
        with pytest.raises(NotImplementedError):
            reader.with_partitions()
        return
    split = reader.with_partitions()
    total = sum(split.partition(i).read().num_rows for i in range(split.num_partitions))
    assert total == reader.read().num_rows


@pytest.mark.parametrize(
    "case", [c for c in CASES if c.index_suffixes], ids=lambda c: c.id
)
def test_copy_without_index(fixtures, tmp_path, case):
    path = copy_without_index(fixtures, tmp_path, case)
    assert [p.name for p in path.parent.iterdir()] == [path.name]
    copy = case.make(fixtures, source=path)
    assert not copy.has_index
    assert_same_rows(copy.read(), case.make(fixtures).read())


def test_select():
    assert ids(select(partitions=False)) == ["cram"]
    assert ids(select(positional=False)) == ["fasta", "fastq", "multi-fa"]
