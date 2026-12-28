"""Invariants that every reader in the shared catalog must keep: batches,
partitions, limits, schemas, region edge cases and pickling."""

import pickle
import warnings

import pyarrow as pa
import pytest
from _arrow import assert_same_rows
from _catalog import CASES, ids, select

import oxbow as ox

REGION_CASES = select(regions=True)
PARTITION_CASES = select(partitions=True)

# The fixtures large enough to split into more than one partition.
SPLITS = {"multi-bam", "multi-vcf", "multi-bcf", "multi-bw", "multi-bb", "multi-fa"}


@pytest.fixture(autouse=True)
def _quiet():
    # Reading regions without an index warns; that is not under test here.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


def _zoom(fixtures, name: str):
    cls = ox.BigWigFile if name.endswith(".bw") else ox.BigBedFile
    return cls(fixtures / name).zoom(0)


ZOOMS = ["sample.bw", "sample.bb", "partition/multi.bw", "partition/multi.bb"]


def _batches(reader, k):
    scan = reader.scan(batch_size=k)
    return scan.schema, list(scan)


@pytest.mark.parametrize("k", [1, 7])
@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_scan_batches_concatenate_to_the_read(fixtures, case, k):
    r = case.make(fixtures, **case.keyed)
    schema, batches = _batches(r, k)
    assert_same_rows(pa.Table.from_batches(batches, schema=schema), r.read())


@pytest.mark.parametrize("k", [1, 2, 7])
@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_scan_batches_are_at_most_batch_size(fixtures, case, k):
    _, batches = _batches(case.make(fixtures, **case.keyed), k)
    assert max(b.num_rows for b in batches) <= k


@pytest.mark.parametrize("name", ZOOMS)
def test_zoom_scan_batches_concatenate_to_the_read(fixtures, name):
    z = _zoom(fixtures, name)
    schema, batches = _batches(z, 1)
    assert_same_rows(pa.Table.from_batches(batches, schema=schema), z.read())


@pytest.mark.parametrize("k", [1, 2, 7])
@pytest.mark.parametrize("name", ZOOMS)
def test_zoom_scan_batches_are_at_most_batch_size(fixtures, name, k):
    _, batches = _batches(_zoom(fixtures, name), k)
    assert max(b.num_rows for b in batches) <= k


@pytest.mark.parametrize("n", [1, 3, 8, 64])
@pytest.mark.parametrize("case", PARTITION_CASES, ids=ids(PARTITION_CASES))
def test_partitions_cover_the_read_once_in_order(fixtures, case, n):
    r = case.make(fixtures, **case.keyed)
    p = r.with_partitions(n)
    if n > 1 and case.id in SPLITS:
        assert p.num_partitions > 1
    parts = pa.concat_tables([p.partition(i).read() for i in range(p.num_partitions)])
    assert_same_rows(parts, r.read())


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_limit_gives_a_prefix(fixtures, case):
    r = case.make(fixtures, **case.keyed)
    full = r.read()
    for m in (0, 1, 3, full.num_rows, full.num_rows + 5):
        assert_same_rows(r.read(limit=m), full.slice(0, m))


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_schema_equals_the_schema_of_read(fixtures, case):
    r = case.make(fixtures, **case.keyed)
    assert r.schema.equals(r.read().schema, check_metadata=True)


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_an_unknown_column_raises_at_the_call(fixtures, case):
    reader = case.make(fixtures)
    # scan() raises before any batch is asked for.
    with pytest.raises(ValueError, match="nope"):
        reader.scan(columns=["nope"])
    with pytest.raises(ValueError, match="nope"):
        reader.read(columns=["nope"])


@pytest.mark.parametrize("case", REGION_CASES, ids=ids(REGION_CASES))
def test_unknown_contig_raises(fixtures, case):
    r = case.make(fixtures, **case.keyed)
    with pytest.raises(ValueError, match="nope"):
        r.with_regions(("nope", 0, 10)).read()


@pytest.mark.parametrize("case", REGION_CASES, ids=ids(REGION_CASES))
def test_region_past_the_contig_end_is_empty(fixtures, case):
    r = case.make(fixtures, **case.keyed)
    chrom = case.region[0]
    end = dict(r.contigs).get(chrom)
    if end is None:
        end = max(r.with_regions((chrom, 0, None)).read().column("end").to_pylist())
    assert r.with_regions((chrom, end + 10, end + 1_000)).read().num_rows == 0


@pytest.mark.parametrize("case", REGION_CASES, ids=ids(REGION_CASES))
def test_zero_length_interval_is_empty(fixtures, case):
    r = case.make(fixtures, **case.keyed)
    chrom = case.region[0]
    pos = r.with_regions(case.region).read(columns=["start"])["start"][0].as_py()
    assert r.with_regions((chrom, pos, pos + 1)).read().num_rows > 0
    assert r.with_regions((chrom, pos, pos)).read().num_rows == 0


@pytest.mark.parametrize("case", REGION_CASES, ids=ids(REGION_CASES))
def test_a_repeated_region_returns_its_rows_once(fixtures, case):
    r = case.make(fixtures, **case.keyed)
    once = r.with_regions(case.region).read()
    assert once.num_rows > 0
    assert_same_rows(r.with_regions([case.region, case.region]).read(), once)


def _roundtrip(r):
    return pickle.loads(pickle.dumps(r))


@pytest.mark.parametrize("case", CASES, ids=ids(CASES))
def test_pickled_reader_reads_the_same(fixtures, case):
    r = case.make(fixtures, **case.keyed)
    assert_same_rows(_roundtrip(r).read(), r.read())


@pytest.mark.parametrize("case", PARTITION_CASES, ids=ids(PARTITION_CASES))
def test_pickled_partition_reads_the_same(fixtures, case):
    p = case.make(fixtures, **case.keyed).with_partitions(3)
    last = p.partition(p.num_partitions - 1)
    assert_same_rows(_roundtrip(last).read(), last.read())


@pytest.mark.parametrize("name", ZOOMS)
def test_pickled_zoom_reads_the_same(fixtures, name):
    z = _zoom(fixtures, name)
    copy = _roundtrip(z)
    assert isinstance(copy, ox.BbiZoom)
    assert copy.level == z.level
    assert_same_rows(copy.read(), z.read())
