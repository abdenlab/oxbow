"""A file as a Dask DataFrame.

Each Dask partition is one partition of the plan of the data source's
declarations, as the core's planner makes it: pieces of similar
compressed size, split by the index. The declared regions say which
records are read, and the declared partitioning how they are split.

Dask's optimizer pushes column selections into the read: a function given
to ``dask.dataframe.from_map`` that takes a ``columns`` keyword is called
with the columns the query uses, so each task builds only those. Dask does
not push row filters into ``from_map``; declared regions are how a Dask
DataFrame reads less of a file.

The divisions are unknown. A Dask division is a value of one sortable
index column, and the natural order of genomic records, by contig and then
start, is not one column.

Columns are converted with Arrow-backed pandas types (``pd.ArrowDtype``),
so nested columns (a CIGAR as a list of structs, tags as a struct) stay
Arrow types rather than Python objects.
"""

from __future__ import annotations

# Dask partitions aim at about this many compressed bytes, which decode to
# pandas frames of roughly the size Dask recommends (about 100 MB).
PARTITION_BYTES = 32 << 20


def _read_partition(source, columns=None, batch_size=None):
    """One Dask partition: a data source holding one partition, with only
    ``columns`` built when Dask asks for fewer."""
    return source.to_pandas(
        columns=list(columns) if columns is not None else None,
        batch_size=batch_size,
    )


def dask_frame(table, batch_size=None):
    """``table`` as a Dask DataFrame (see the module's docstring)."""
    import dask.dataframe as dd
    import pandas as pd

    from ._regions import Partition

    if table._partition is not None or table._no_partitions is not None:
        # One partition, or a format that makes no partitions (CRAM): one
        # Dask partition, read through the format's own scan.
        sources = [table]
    else:
        parts = table._plan(*table._default_partitioning(PARTITION_BYTES))
        if not parts:
            parts = [Partition({"parts": [], "bytes": 0}, table._source.size)]
        sources = [table._at(p) for p in parts]
    meta = table.schema.empty_table().to_pandas(types_mapper=pd.ArrowDtype)
    return dd.from_map(
        _read_partition,
        sources,
        meta=meta,
        label=f"oxbow-{table._format}",
        batch_size=batch_size,
    )
