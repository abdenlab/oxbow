"""Files as Dask DataFrames: one Dask partition per piece of the file,
columns pushed into the read, and tables sent to worker processes."""

import pytest

dd = pytest.importorskip("dask.dataframe")
import dask
import dask.base
import dask.config
import pandas as pd

import oxbow as ox


@pytest.fixture
def bam(fixtures):
    return ox.BamFile(fixtures / "partition" / "multi.bam")


def test_every_record_in_pieces(bam):
    ddf = bam.with_partitions(min_bytes=8 << 10).to_dask()
    assert ddf.npartitions > 2
    assert not ddf.known_divisions
    got = ddf.compute()
    want = bam.to_pandas()
    pd.testing.assert_frame_equal(got.reset_index(drop=True), want)
    assert isinstance(got.dtypes["cigar"], pd.ArrowDtype)
    # By default the pieces are about 32 MiB, so this small file is one,
    # plus the unplaced reads.
    assert bam.to_dask().npartitions == 2
    assert bam.with_partitions(4).to_dask().npartitions <= 5
    # A declared minimum size.
    assert bam.with_partitions(min_bytes=8 << 10).to_dask().npartitions > 2


ASKED = []


SIZES = []


def _recording(source, columns=None, batch_size=None):
    import oxbow._dask

    ASKED.append(columns)
    SIZES.append(batch_size)
    return oxbow._dask._read_partition(source, columns=columns, batch_size=batch_size)


def test_columns_are_pushed_into_the_read(bam, monkeypatch):
    from oxbow import _dask

    original = _dask._read_partition
    monkeypatch.setattr(_dask, "_read_partition", _recording)
    ASKED.clear()
    ddf = bam.with_partitions(min_bytes=8 << 10).to_dask()
    monkeypatch.setattr(_dask, "_read_partition", original)
    out = ddf[["name", "mapping_quality"]].compute()
    assert list(out.columns) == ["name", "mapping_quality"]
    assert ASKED and all(sorted(c) == ["mapping_quality", "name"] for c in ASKED)
    ASKED.clear()
    total = ddf.mapping_quality.sum().compute()
    assert (
        total
        == bam.read(columns=["mapping_quality"])["mapping_quality"].to_pandas().sum()
    )
    assert ASKED and all(list(c) == ["mapping_quality"] for c in ASKED)


def test_regions(bam):
    regions = ["c1:1-20,000", ox.union("c2:1-1,000", "c2:5,001-6,000"), "c3"]
    src = bam.with_regions(regions).with_partitions(3)
    ddf = src.to_dask()
    assert 1 <= ddf.npartitions <= 3
    got = ddf.compute().reset_index(drop=True)
    pd.testing.assert_frame_equal(got, src.to_pandas())
    region = ox.union("c1:1-200,000", "c2")
    split = bam.with_regions(region).with_partitions(3).to_dask()
    assert split.npartitions <= 3
    pd.testing.assert_frame_equal(
        split.compute().reset_index(drop=True),
        bam.with_regions(region).to_pandas(),
    )
    # One partition of a source is one Dask partition.
    assert src.partition(1).to_dask().npartitions == 1


def test_worker_processes(bam):
    ddf = bam.with_partitions(min_bytes=8 << 10).to_dask()
    with dask.config.set(scheduler="processes", num_workers=2):
        names = ddf[["name"]].compute()
    assert len(names) == bam.read().num_rows


def test_the_graph_is_deterministic(bam):
    assert dask.base.tokenize(
        bam.with_partitions(min_bytes=8 << 10).to_dask()
    ) == dask.base.tokenize(bam.with_partitions(min_bytes=8 << 10).to_dask())


def test_batch_size_reaches_each_read(bam, monkeypatch):
    from oxbow import _dask

    original = _dask._read_partition
    monkeypatch.setattr(_dask, "_read_partition", _recording)
    SIZES.clear()
    ddf = bam.with_partitions(min_bytes=8 << 10).to_dask(batch_size=7)
    monkeypatch.setattr(_dask, "_read_partition", original)
    assert len(ddf.compute()) == bam.read().num_rows
    assert SIZES and all(s == 7 for s in SIZES)


def test_to_dask_keywords(bam):
    # Dask selects columns itself; to_dask takes only batch_size.
    with pytest.raises(TypeError):
        bam.to_dask(columns=["name"])
    with pytest.raises(ValueError, match="batch_size"):
        bam.to_dask(batch_size=0)
    with pytest.raises(TypeError, match="batch_size"):
        bam.to_dask(batch_size=1.5)
