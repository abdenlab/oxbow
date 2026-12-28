"""Measure the source adapters' ``block_size`` and ``merge_gap``.

Times region queries of a BAM over a grid of the two knobs, for each
adapter given, and counts what each query costs the source: calls to
``read_ranges`` (round trips for a remote source), ranges, bytes fetched,
and calls to ``size``. The remote adapters keep the size after the first
call, so only that one costs a HEAD request. The table is opened once per
adapter, so the index read is not counted.

    uv run python bench/adapters.py --local chr20.bam
    uv run python bench/adapters.py --fsspec https://.../file.bam
    uv run --with obstore python bench/adapters.py --obstore https://.../file.bam

Each query is run ``--reps`` times and its median time kept; a row of the
output sums the medians over the query positions. ``--json`` writes every
measurement for later analysis.
"""

from __future__ import annotations

import argparse
import json
import statistics
import time

import oxbow as ox
from oxbow import io as oxio

KiB = 1024
BLOCKS = [4 * KiB, 16 * KiB, 64 * KiB, 256 * KiB]
GAPS = [0, 32 * KiB, 128 * KiB, 512 * KiB, 2048 * KiB]
SIZES = [10_000, 100_000, 1_000_000]


def instrument(src: oxio.Source) -> dict:
    """Count the source's calls by shadowing its methods on the instance.
    ``size`` is a property, so the class is swapped for a counting subclass."""
    stats = {"calls": 0, "ranges": 0, "bytes": 0, "heads": 0}
    inner = src.read_ranges

    def read_ranges(ranges):
        stats["calls"] += 1
        stats["ranges"] += len(ranges)
        out = inner(ranges)
        stats["bytes"] += sum(len(b) for b in out)
        return out

    src.read_ranges = read_ranges
    base = type(src)

    class Counted(base):
        @property
        def size(self):
            stats["heads"] += 1
            return base.size.fget(self)

    src.__class__ = Counted
    return stats


def open_adapter(kind: str, where: str) -> tuple[oxio.Source, ox.BamFile]:
    if kind == "local":
        src = oxio.LocalFile(where)
        return src, ox.BamFile(src)
    if kind == "filelike":
        # The file must stay open for the adapter to read.
        src = oxio.FileLike(open(where, "rb"))  # noqa: SIM115
        return src, ox.BamFile(src, oxio.LocalFile(where + ".bai"))
    if kind == "fsspec":
        src = oxio.FsspecFile(where)
        return src, ox.BamFile(src)
    if kind == "obstore":
        from obstore.store import HTTPStore

        base, name = where.rsplit("/", 1)
        src = oxio.ObstoreFile(HTTPStore.from_url(base), name)
        return src, ox.BamFile(src)
    raise ValueError(kind)


def run(
    kind: str, where: str, chrom: str, starts: list[int], reps: int, blocks, gaps, sizes
) -> list[dict]:
    src, bam = open_adapter(kind, where)
    t0 = time.perf_counter()
    _ = src.size  # the first lookup, timed
    print(
        f"  {kind}: the first size() takes {1000 * (time.perf_counter() - t0):.1f} ms",
        flush=True,
    )
    stats = instrument(src)
    out = []
    for block in blocks:
        for gap in gaps:
            src.block_size, src.merge_gap = block, gap
            for size in sizes:
                for start in starts:
                    times, errors, rows = [], 0, None
                    for _ in range(reps):
                        for k in stats:
                            stats[k] = 0
                        t0 = time.perf_counter()
                        try:
                            rows = bam.read(chrom, start, start + size).num_rows
                        except Exception as e:  # noqa: BLE001 - a remote source can drop a connection
                            errors += 1
                            print(f"  error: {e}", flush=True)
                            continue
                        times.append(time.perf_counter() - t0)
                    if times:
                        out.append(
                            {
                                "adapter": kind,
                                "block": block,
                                "gap": gap,
                                "size": size,
                                "start": start,
                                "rows": rows,
                                "seconds": statistics.median(times),
                                "errors": errors,
                                **stats,
                            }
                        )
            print(f"  {kind} block={block // KiB}K gap={gap // KiB}K done", flush=True)
    return out


def summary(rows: list[dict]) -> str:
    """One table per adapter and query size: the sums over positions."""
    lines = []
    keys = sorted({(r["adapter"], r["size"]) for r in rows}, key=lambda k: (k[0], k[1]))
    for adapter, size in keys:
        sel = [r for r in rows if r["adapter"] == adapter and r["size"] == size]
        configs = sorted({(r["block"], r["gap"]) for r in sel})
        lines.append(
            f"\n{adapter}, {size:,} bp windows ({len({r['start'] for r in sel})} positions)"
        )
        lines.append(
            f"{'block':>7} {'gap':>7} {'ms':>9} {'calls':>6} {'ranges':>7} {'MB':>8} {'size()':>7}"
        )
        for block, gap in configs:
            c = [r for r in sel if (r["block"], r["gap"]) == (block, gap)]
            lines.append(
                f"{block // KiB:>6}K {gap // KiB:>6}K {1000 * sum(r['seconds'] for r in c):>9.1f} {sum(r['calls'] for r in c):>6} "
                f"{sum(r['ranges'] for r in c):>7} {sum(r['bytes'] for r in c) / 1e6:>8.2f} {sum(r['heads'] for r in c):>7}"
            )
    return "\n".join(lines)


def main() -> None:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument(
        "--local",
        help="a local BAM (with .bai beside it); also measured as a file-like object",
    )
    p.add_argument("--fsspec", help="a BAM URL read through fsspec")
    p.add_argument("--obstore", help="a BAM URL read through obstore's HTTPStore")
    p.add_argument("--chrom", default="20")
    p.add_argument("--starts", default="2000000,4500000,7000000,9500000")
    p.add_argument("--reps", type=int, default=3)
    p.add_argument(
        "--blocks", default=",".join(str(b // KiB) for b in BLOCKS), help="KiB"
    )
    p.add_argument("--gaps", default=",".join(str(g // KiB) for g in GAPS), help="KiB")
    p.add_argument("--sizes", default=",".join(map(str, SIZES)))
    p.add_argument("--json", help="write every measurement here")
    a = p.parse_args()
    starts = [int(x) for x in a.starts.split(",")]
    blocks = [int(x) * KiB for x in a.blocks.split(",")]
    gaps = [int(x) * KiB for x in a.gaps.split(",")]
    sizes = [int(x) for x in a.sizes.split(",")]
    rows: list[dict] = []
    for kind, where in [
        ("local", a.local),
        ("filelike", a.local),
        ("fsspec", a.fsspec),
        ("obstore", a.obstore),
    ]:
        if where:
            rows += run(kind, where, a.chrom, starts, a.reps, blocks, gaps, sizes)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(rows, f)
    print(summary(rows))


if __name__ == "__main__":
    main()
