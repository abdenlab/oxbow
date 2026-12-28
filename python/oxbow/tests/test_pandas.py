"""A data source as a pandas DataFrame with Arrow-backed types."""

import pathlib

import pyarrow as pa
import pytest

pd = pytest.importorskip("pandas")

import oxbow as ox


def test_to_pandas_keeps_arrow_types(fixtures: pathlib.Path):
    src = ox.BamFile(fixtures / "partition" / "multi.bam").with_regions("c1:1-20,000")
    df = src.to_pandas()
    assert all(isinstance(t, pd.ArrowDtype) for t in df.dtypes)
    assert df.dtypes["cigar"].pyarrow_dtype == src.schema.field("cigar").type
    # The values and types come back from pandas; nullability and the
    # schema's metadata do not.
    back, want = pa.Table.from_pandas(df, preserve_index=False), src.read()
    assert back.to_pylist() == want.to_pylist()
    assert [f.type for f in back.schema] == [f.type for f in want.schema]
    small = src.to_pandas(columns=["name", "start"], limit=5)
    assert list(small.columns) == ["name", "start"] and len(small) == 5
