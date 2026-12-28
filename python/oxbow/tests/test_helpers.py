"""Tests of the test helpers in _arrow.py."""

import pyarrow as pa
import pytest
from _arrow import assert_same_rows

import oxbow as ox


def _two_dictionaries() -> tuple[pa.Table, pa.Table]:
    """Two tables with the same rows, whose dictionary column has one
    dictionary in one chunk on the left and a different dictionary in each
    of two chunks on the right."""
    strings = pa.dictionary(pa.int32(), pa.string())
    schema = pa.schema([("chrom", strings), ("pos", pa.int64())])
    whole = pa.table(
        {
            "chrom": pa.array(["a", "b", "b", "c"]).dictionary_encode(),
            "pos": [1, 2, 3, 4],
        },
        schema=schema,
    )
    first = pa.table(
        {"chrom": pa.array(["a", "b"]).dictionary_encode(), "pos": [1, 2]},
        schema=schema,
    )
    second = pa.table(
        {"chrom": pa.array(["b", "c"]).dictionary_encode(), "pos": [3, 4]},
        schema=schema,
    )
    return whole, pa.concat_tables([first, second])


def test_accepts_the_same_rows_with_different_dictionaries():
    whole, chunked = _two_dictionaries()
    # This pair is the reason for the helper: each chunk has its own
    # dictionary, and Table.equals can count that as a difference.
    left, right = chunked.column("chrom").chunks
    assert isinstance(left, pa.DictionaryArray)
    assert isinstance(right, pa.DictionaryArray)
    assert not left.dictionary.equals(right.dictionary)
    assert_same_rows(whole, chunked)


def test_accepts_a_bam_read_in_batches(fixtures):
    bam = ox.BamFile(fixtures / "partition" / "multi.bam")
    batched = bam.read(batch_size=1000)
    assert batched.column("chrom").num_chunks > 1
    assert_same_rows(bam.read(), batched)


def test_fails_for_a_changed_value():
    whole, chunked = _two_dictionaries()
    changed = chunked.set_column(1, "pos", pa.array([1, 2, 30, 4]))
    with pytest.raises(AssertionError, match=r"column 'pos' differs first at row 2"):
        assert_same_rows(whole, changed)
    other = pa.table(
        {
            "chrom": pa.array(["a", "b", "x", "c"]).dictionary_encode(),
            "pos": [1, 2, 3, 4],
        },
        schema=whole.schema,
    )
    with pytest.raises(AssertionError, match=r"column 'chrom' differs first at row 2"):
        assert_same_rows(whole, other)


def test_fails_for_a_missing_row():
    whole, _ = _two_dictionaries()
    with pytest.raises(AssertionError, match="4 rows against 3"):
        assert_same_rows(whole, whole.slice(0, 3))


def test_fails_for_a_different_column_order():
    whole, _ = _two_dictionaries()
    with pytest.raises(AssertionError, match="the schemas differ"):
        assert_same_rows(whole, whole.select(["pos", "chrom"]))


def test_fails_for_different_schema_metadata_unless_told_not_to_check_it():
    whole, _ = _two_dictionaries()
    tagged = whole.replace_schema_metadata({"a": "b"})
    with pytest.raises(AssertionError, match="the schemas differ"):
        assert_same_rows(whole, tagged)
    assert_same_rows(whole, tagged, check_metadata=False)


def test_fails_for_a_dictionary_on_one_side_only():
    whole, _ = _two_dictionaries()
    plain = whole.set_column(0, "chrom", whole.column("chrom").cast(pa.string()))
    with pytest.raises(AssertionError, match="the schemas differ"):
        assert_same_rows(whole, plain)
