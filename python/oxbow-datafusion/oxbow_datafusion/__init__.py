"""oxbow tables as DataFusion table providers.

A table reads its file through ``object_store`` in Rust, from a path or a
URL, and crosses to datafusion-python through its FFI, so partitions and
filter pushdown run natively. The usual entry point is
``to_datafusion()`` on an oxbow file class; ``open_table`` is the
same thing without an oxbow file class. Its ``regions`` argument needs
oxbow, which reads the region forms.

    import datafusion
    import oxbow as ox

    ctx = datafusion.SessionContext()
    ox.BamFile("s3://bucket/sample.bam").to_datafusion(ctx, "reads")
    ctx.sql("SELECT count(*) FROM reads WHERE chrom = 'chr1' AND start < 1000000").show()
"""

from . import _core
from ._core import DATAFUSION_MAJOR, Table, __version__

__all__ = ["DATAFUSION_MAJOR", "Table", "__version__", "open_table"]


def _intervals(regions):
    """The intervals of ``regions``, in any form that oxbow's
    ``with_regions`` takes, as ``(chrom, start, end)`` tuples."""
    try:
        import oxbow
    except ImportError as e:
        raise ImportError("open_table(regions=...) needs oxbow, which reads the region forms") from e
    if isinstance(regions, oxbow.Unplaced):
        raise NotImplementedError("DataFusion does not read the unplaced records as a declaration; use read()")
    table = oxbow.union(regions).to_arrow()
    return list(zip(*(table.column(c).to_pylist() for c in ("chrom", "start", "end"))))


def open_table(
    kind,
    url,
    *,
    index=None,
    gzi=None,
    options="{}",
    level=None,
    storage_options=None,
    credentials=None,
    batch_size=None,
    min_partition_bytes=None,
    regions=None,
    partitions=None,
):
    """A file as a DataFusion table.

    ``kind`` names the format, such as ``"bam"``, and ``url`` is a path or
    URL. ``regions`` limits the table to the union of the intervals in it,
    as ``with_regions`` reads them: a region string such as
    ``"chr1:10,001-11,000"``, a ``(chrom, start, end)`` tuple, a region
    made by ``oxbow.union``, a table of intervals, or a list of strings
    and tuples. None reads every record. The other arguments are those of
    ``oxbow_datafusion._core.open_table``: see its documentation.
    """
    return _core.open_table(
        kind,
        url,
        index=index,
        gzi=gzi,
        options=options,
        level=level,
        storage_options=storage_options,
        credentials=credentials,
        batch_size=batch_size,
        min_partition_bytes=min_partition_bytes,
        regions=None if regions is None else _intervals(regions),
        partitions=partitions,
    )
