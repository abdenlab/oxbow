"""A data source as a DataFusion table, through the ``oxbow-datafusion``
package.

The table reads the file again through ``object_store`` in Rust, with the
same path, options and companions as the data source, so queries are split
into partitions and decoded outside the GIL.
"""

from __future__ import annotations

from ._base import _source_url


def table_provider(
    table,
    ctx=None,
    name=None,
    *,
    storage_options=None,
    credentials=None,
    min_partition_bytes=None,
    partitions=None,
    regions=None,
):
    """``table`` as a DataFusion table (see ``to_datafusion``)."""
    try:
        # Built and installed by crates/oxbow-datafusion, not in this venv.
        import oxbow_datafusion  # pyright: ignore[reportMissingImports] -- see above
    except ImportError as e:
        raise ImportError("to_datafusion needs the oxbow-datafusion package") from e

    args = table._engine_args()
    # The data source has already found its companions, or been told there
    # are none: "none" keeps DataFusion from looking again.
    index = _source_url(table._index, "index", "DataFusion") or "none"
    gzi = _source_url(args.pop("gzi", None), ".gzi", "DataFusion") or "none"
    provider = oxbow_datafusion.open_table(
        url=_source_url(table._source, "file", "DataFusion"),
        index=index,
        gzi=gzi,
        storage_options=storage_options,
        credentials=credentials,
        min_partition_bytes=min_partition_bytes,
        partitions=partitions,
        # A list of (chrom, start, end) tuples, which open_table reads as
        # with_regions does.
        regions=regions,
        **args,
    )
    if ctx is not None:
        if name is None:
            raise ValueError("give a name to register the table under")
        ctx.register_table(name, provider)
    return provider
