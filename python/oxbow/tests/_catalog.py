"""A catalog of one reader setup per format and fixture, for tests that check
the same behavior across formats.

Import it from a test module as ``from _catalog import CASES, ids, select``.
pytest puts the tests directory on ``sys.path``, since it has no
``__init__.py``.
"""

from __future__ import annotations

import pathlib
import shutil
from collections.abc import Callable
from dataclasses import dataclass, field

import oxbow as ox

# The same layout as tests/test_interval.py, with the column numbers given,
# so that a copy without its index opens too.
BED_FIELDS = [
    None,
    None,
    None,
    ("name", "string"),
    ("score", "string"),
    ("strand", "string"),
    ("thick_start", "i64"),
    ("thick_end", "i64"),
    ("rgb", "string"),
]
INTERVAL_LAYOUT = {
    "fields": BED_FIELDS,
    "chrom_column": 1,
    "start_column": 2,
    "end_column": 3,
}


def _maker(cls, path: str, **defaults) -> Callable:
    """A function ``make(fixtures, source=None, **kwargs)`` that opens
    ``fixtures / path``, or ``source`` when given, with ``cls``. A default
    that is callable is called with the fixtures path, for arguments that
    name another fixture. ``kwargs`` override the defaults."""

    def make(fixtures: pathlib.Path, source=None, **kwargs):
        args = {k: v(fixtures) if callable(v) else v for k, v in defaults.items()}
        args.update(kwargs)
        return cls(fixtures / path if source is None else source, **args)

    return make


@dataclass(frozen=True)
class Case:
    """One reader setup.

    ``make(fixtures, source=None, **kwargs)`` opens the fixture, or
    ``source`` with the same arguments; ``kwargs`` override them.
    ``positional``: the output has ``chrom``, ``start`` and ``end`` columns.
    ``indexed``: an index is present and used. ``regions``: ``with_regions``
    reads with this setup. ``partitions``: ``with_partitions`` works.
    ``index_suffixes``: the suffixes of the index companions beside
    ``path``. ``text``: a plain-text format, in which an empty file is a
    valid file. ``region``: a 0-based half-open ``(chrom, start, end)`` that
    holds at least one record; for FASTA, a range within one sequence.
    ``keyed``: the constructor arguments that turn every keyed column on
    (tags, INFO and genotypes, attributes), for tests that compare whole
    tables; ``make`` alone opens the bare constructor, with none.
    """

    id: str
    path: str
    make: Callable
    positional: bool
    indexed: bool
    regions: bool
    partitions: bool
    index_suffixes: tuple[str, ...]
    text: bool
    region: tuple[str, int, int] | None
    keyed: dict = field(default_factory=dict)


# The constructor arguments that turn every keyed column of a format on.
# GFF and GTF discover from the whole file: in the GTF fixture, ``tag`` has
# one value in the first 1,024 records and two in a later one, so the keys
# that ``True`` finds would not read the whole file.
KEYED = {
    ox.BamFile: {"tags": True},
    ox.SamFile: {"tags": True},
    ox.CramFile: {"tags": True},
    ox.VcfFile: {"info_fields": True, "samples": "*"},
    ox.BcfFile: {"info_fields": True, "samples": "*"},
    ox.GffFile: {"attributes": ox.discover(-1)},
    ox.GtfFile: {"attributes": ox.discover(-1)},
}


def _case(id, path, cls, defaults=None, **flags) -> Case:
    return Case(
        id=id,
        path=path,
        make=_maker(cls, path, **(defaults or {})),
        keyed=KEYED.get(cls, {}),
        **flags,
    )


_POS = {"positional": True, "regions": True, "partitions": True}

# fmt: off
CASES = [
    _case(
        "bam", "sample.bam", ox.BamFile,
        indexed=True, index_suffixes=(".bai",), text=False,
        region=("chr1", 10_000, 11_000), **_POS,
    ),
    _case(
        "bam-noindex", "sample.bam", ox.BamFile, {"index": False},
        indexed=False, index_suffixes=(".bai",), text=False,
        region=("chr1", 10_000, 11_000), **_POS,
    ),
    _case(
        "sam", "sample.sam.gz", ox.SamFile,
        indexed=True, index_suffixes=(".tbi",), text=True,
        region=("chr1", 10_000, 11_000), **_POS,
    ),
    _case(
        "cram", "cram/reads.cram", ox.CramFile,
        {"reference": lambda fx: fx / "cram" / "ref.fa"},
        positional=True, indexed=True, regions=True, partitions=False,
        index_suffixes=(".crai",), text=False, region=("c1", 0, 200),
    ),
    _case(
        "vcf", "sample.vcf.gz", ox.VcfFile,
        indexed=True, index_suffixes=(".tbi",), text=True,
        region=("1", 65_000, 70_000), **_POS,
    ),
    _case(
        "bcf", "sample.bcf", ox.BcfFile,
        indexed=True, index_suffixes=(".csi",), text=False,
        region=("1", 65_000, 70_000), **_POS,
    ),
    _case(
        "bed", "sample.bed.gz", ox.BedFile,
        indexed=True, index_suffixes=(".tbi",), text=True,
        region=("chr1", 1_100_000, 1_600_000), **_POS,
    ),
    _case(
        "gff", "sample.sorted.gff.gz", ox.GffFile,
        indexed=True, index_suffixes=(".tbi",), text=True,
        region=("chr1", 497_000, 498_000), **_POS,
    ),
    _case(
        "gtf", "sample.sorted.gtf.gz", ox.GtfFile,
        indexed=True, index_suffixes=(".tbi",), text=True,
        region=("chr1", 40_988_000, 40_989_000), **_POS,
    ),
    _case(
        "interval", "sample.bed.gz", ox.IntervalFile, INTERVAL_LAYOUT,
        indexed=True, index_suffixes=(".tbi",), text=True,
        region=("chr1", 1_100_000, 1_600_000), **_POS,
    ),
    # A bigWig or bigBed file holds its own index.
    _case(
        "bigwig", "sample.bw", ox.BigWigFile,
        indexed=True, index_suffixes=(), text=False,
        region=("chr21", 9_486_000, 9_487_000), **_POS,
    ),
    _case(
        "bigbed", "sample.bb", ox.BigBedFile,
        indexed=True, index_suffixes=(), text=False,
        region=("chr21", 14_797_000, 14_799_000), **_POS,
    ),
    _case(
        "fasta", "slices.fa", ox.FastaFile,
        positional=False, indexed=True, regions=False, partitions=True,
        index_suffixes=(".fai",), text=True, region=("chrA", 0, 10),
    ),
    _case(
        "fastq", "sample.fastq", ox.FastqFile,
        positional=False, indexed=False, regions=False, partitions=True,
        index_suffixes=(), text=True, region=None,
    ),
    _case(
        "multi-bam", "partition/multi.bam", ox.BamFile,
        indexed=True, index_suffixes=(".bai",), text=False,
        region=("c1", 0, 20_000), **_POS,
    ),
    _case(
        "multi-vcf", "partition/multi.vcf.gz", ox.VcfFile,
        indexed=True, index_suffixes=(".tbi",), text=True,
        region=("c1", 0, 20_000), **_POS,
    ),
    _case(
        "multi-bcf", "partition/multi.bcf", ox.BcfFile,
        indexed=True, index_suffixes=(".csi",), text=False,
        region=("c1", 0, 20_000), **_POS,
    ),
    _case(
        "multi-bw", "partition/multi.bw", ox.BigWigFile,
        indexed=True, index_suffixes=(), text=False,
        region=("c1", 0, 20_000), **_POS,
    ),
    _case(
        "multi-bb", "partition/multi.bb", ox.BigBedFile,
        indexed=True, index_suffixes=(), text=False,
        region=("c1", 0, 20_000), **_POS,
    ),
    _case(
        "multi-fa", "partition/multi.fa", ox.FastaFile,
        positional=False, indexed=True, regions=False, partitions=True,
        index_suffixes=(".fai",), text=True, region=("s0", 0, 100),
    ),
]
# fmt: on


def ids(cases) -> list[str]:
    """The ids of ``cases``, for ``pytest.mark.parametrize(ids=...)``."""
    return [c.id for c in cases]


def select(**flags) -> list[Case]:
    """The cases whose attributes equal every one of ``flags``, such as
    ``select(regions=True, text=False)``."""
    return [c for c in CASES if all(getattr(c, k) == v for k, v in flags.items())]


def copy_without_index(fixtures: pathlib.Path, tmp_path: pathlib.Path, case: Case):
    """A copy of the case's data file alone, in ``tmp_path``, with the same
    file name and none of its index companions."""
    src = fixtures / case.path
    dest = tmp_path / "noindex" / src.name
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dest)
    return dest
