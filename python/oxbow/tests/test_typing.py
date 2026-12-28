"""The public type names in ``oxbow.typing``, and the call forms that the
contract accepts, which a type checker must not flag.

The functions named ``test_forms_*`` are type fixtures as well as tests:
pyright reads this file, and each line also runs on the fixtures.
"""

import inspect
import io
import subprocess
import sys
import types
import typing
from pathlib import Path

import fsspec
import numpy as np
import pandas as pd
import polars as pl
import pyarrow as pa
import pytest

import oxbow as ox
import oxbow.io
import oxbow.typing as ot


def test_every_name_in_all_exists():
    for name in ot.__all__:
        assert hasattr(ot, name), name


def test_the_names_are_not_in_the_oxbow_namespace():
    for name in ot.__all__:
        assert name not in ox.__all__, name
        # Contigs and the others are defined in submodules, so only the
        # top-level namespace is checked.
        assert not hasattr(ox, name), name


def test_import_oxbow_does_not_load_oxbow_typing():
    code = "import sys, oxbow; print('oxbow.typing' in sys.modules)"
    out = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert out.stdout.strip() == "False"


def test_import_oxbow_loads_no_optional_library():
    # The modules import oxbow._types at runtime; the optional libraries'
    # types stay under TYPE_CHECKING.
    optional = ["dask", "datafusion", "duckdb", "fsspec", "obstore", "pandas", "polars"]
    code = f"import sys, oxbow; print([m for m in {optional!r} if m in sys.modules])"
    out = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert out.stdout.strip() == "[]"


# A module that imports only "oxbow.typing as ot", the form in which a
# string forward reference inside an alias would fail to resolve.
_USER_MODULE = """
import oxbow.typing as ot

def f(
    source: ot.SourceLike,
    regions: ot.RegionDecl,
    item: ot.RegionLike,
    table: ot.TableLike,
    selection: ot.Selection,
    decl: ot.FieldDecl,
    knobs: ot.SourceKnobs,
) -> None: ...
"""


def test_get_type_hints_resolves_the_aliases_in_user_code():
    module = types.ModuleType("user_module")
    exec(_USER_MODULE, module.__dict__)  # noqa: S102
    hints = typing.get_type_hints(module.f)
    assert hints["source"] == ot.SourceLike
    assert hints["regions"] == ot.RegionDecl
    assert hints["item"] == ot.RegionLike
    assert hints["table"] == ot.TableLike


def _forward_refs(tp, seen=None):
    seen = set() if seen is None else seen
    if id(tp) in seen:
        return []
    seen.add(id(tp))
    if isinstance(tp, (str, typing.ForwardRef)):
        return [tp]
    if typing.get_origin(tp) is typing.Literal:
        # A Literal's arguments are values, not types.
        return []
    found = []
    for arg in typing.get_args(tp):
        found += _forward_refs(arg, seen)
    return found


def test_no_alias_holds_a_forward_reference():
    for name in ot.__all__:
        value = getattr(ot, name)
        if inspect.isclass(value):
            # A TypedDict or Protocol: check its field types.
            if typing.is_typeddict(value):
                for field in typing.get_type_hints(value).values():
                    assert not _forward_refs(field), (name, field)
            continue
        assert not _forward_refs(value), name


# The TypedDict keys against what runs.


def test_kernel_report_keys_match_a_state_report():
    from oxbow import _core
    from oxbow._types import KernelReport

    table = pa.table({"chrom": ["c1", "c2"], "start": [0, 5], "end": [10, 15]})
    g = ox.grid(contigs=[("c1", 100)], bin_size=10)._core
    op = _core.Operator("rasterize", g, '{"aggregates": ["count"]}', table.schema)
    state = op.state(g.groups(1)[0])
    state.push(table)
    _, report = state.finish()
    assert set(report) == set(KernelReport.__annotations__)
    assert KernelReport.__required_keys__ == frozenset(report)


def test_field_decl_keys_match_the_tags(fixtures):
    tags = ox.BamFile(fixtures / "sample.bam").with_tags().tags
    assert tags
    keys = ot.FieldDecl.__required_keys__ | ot.FieldDecl.__optional_keys__
    assert ot.FieldDecl.__required_keys__ == {"name", "type"}
    for decl in tags:
        assert set(decl) == keys


def test_source_knobs_match_the_source_keywords():
    params = inspect.signature(oxbow.io.Source.__init__).parameters
    keywords = {n for n, p in params.items() if p.kind is p.KEYWORD_ONLY}
    assert set(ot.SourceKnobs.__optional_keys__) == keywords
    assert not ot.SourceKnobs.__required_keys__


def test_exclude_and_selection():
    ex: ot.Exclude = {"exclude": ["DP"]}
    assert typing.get_args(ot.Selection)[-1] is ot.Exclude
    assert ex["exclude"] == ["DP"]


# The forms the contract accepts. Each is a type fixture and runs.


def test_forms_with_regions(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    windows = [("chr1", 0, 1000), ("chr1", 500, 1500)]
    declared = [
        bam.with_regions("chr1:1-1,000"),
        bam.with_regions(("chr1", 0, 1000)),
        bam.with_regions(("chr1", 0, None)),
        bam.with_regions(ox.union("chr1:1-100", ("chr2", 0, 100))),
        bam.with_regions(pa.table({"chrom": ["chr1"], "start": [0], "end": [10]})),
        bam.with_regions(ox.unplaced()),
        bam.with_regions(None),
        bam.with_regions(["chr1:1-100", ("chr2", 0, 100)]),
        bam.with_regions(windows),
    ]
    for source in declared:
        assert source.regions is None or isinstance(
            source.regions, (ox.Region, ox.Unplaced)
        )


def test_forms_union_tables():
    columns = {"chrom": ["c1"], "start": [0], "end": [10]}
    for item in (
        pa.table(columns),
        pl.DataFrame(columns),
        pd.DataFrame(columns),
        columns,
    ):
        assert ox.union(item) == ox.union(("c1", 0, 10))


def test_forms_regions_list_and_iterator_of_tuples(fixtures):
    # A list or an iterator of intervals is a collection; a tuple is not.
    bam = ox.BamFile(fixtures / "sample.bam")
    pair = (("chr1", 0, 10), ("chr1", 5, 20))
    assert bam.with_regions(list(pair)).regions == ox.union(("chr1", 0, 20))
    assert bam.with_regions(iter(pair)).regions == ox.union(("chr1", 0, 20))


def test_forms_declarations(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    for tags in (True, False, [], ox.discover(10), bam.with_tags().tags):
        bam.with_tags(tags)
    bam.with_tags([("NM", "i"), {"name": "XS", "type": int}])

    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz")
    names: list[str] = ["gene_name"]
    for attributes in (True, False, [], ox.discover(10), names, gff.attributes):
        gff.with_attributes(attributes)
    gff.with_attributes(["gene_name", ("tag", "list")])

    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    keys: list[str] = ["AC"]
    for info in (True, False, [], ox.discover(10), keys, vcf.header_info_defs):
        vcf.with_info_fields(info)
    vcf.with_info_fields(vcf.with_info_fields("*").info_fields)
    vcf.with_info_fields([{"key": "XX", "number": "A", "type": "Float"}])
    vcf.with_info_fields([{"name": "XX", "type": float, "list": True}])
    decl: ot.FieldDecl = {"name": "YY", "type": "int"}
    vcf.with_info_fields([decl])


def test_forms_undeclared(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    ex: ot.Exclude = {"exclude": ["RG"]}
    # Annotated, since a dict in an unannotated tuple is inferred as
    # dict[str, list[str]], which is not an Exclude.
    selections: list[ot.Selection] = [True, "*", ["NM"], {"exclude": ["NM"]}, ex]
    for undeclared in selections:
        bam.with_tags(False, undeclared=undeclared)
    bam.with_tags(False, undeclared={"exclude": ["NM"]})


def test_forms_sources(fixtures):
    path = fixtures / "sample.fastq"
    data = path.read_bytes()
    with open(path, "rb") as f:
        sources: list[ot.SourceLike] = [
            str(path),
            Path(path),
            data,
            io.BytesIO(data),
            f,
            (fsspec.filesystem("file"), str(path)),
            oxbow.io.LocalFile(path, block_size=4096),
        ]
        for source in sources:
            assert ox.FastqFile(source).read().num_rows > 0


def test_forms_to_polars(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    frame: pl.DataFrame = bam.to_polars(limit=3)
    lazy: pl.LazyFrame = bam.to_polars(lazy=True)
    assert frame.height == 3
    assert lazy.head(3).collect().height == 3


def test_forms_scan_takes_no_region(fixtures):
    bed = ox.BedFile(fixtures / "sample.bed.gz")
    with pytest.raises(TypeError, match="takes no region"):
        bed.read("chr1")  # pyright: ignore[reportArgumentType] -- wrong on purpose: checks the error


def test_forms_arrow_stream_exportable():
    table = pa.table({"x": [1, 2]})
    exportables: list[ot.ArrowStreamExportable] = [
        table,
        table.to_batches()[0],
        table.to_reader(),
        pl.DataFrame({"x": [1, 2]}),
        pd.DataFrame({"x": [1, 2]}),
    ]
    for item in exportables:
        assert hasattr(item, "__arrow_c_stream__")


def test_forms_numpy_counts_and_names(fixtures):
    # A NumPy integer is a count, and a NumPy array of names is a list of
    # names, as the runtime takes them.
    n = np.int64
    bam = ox.BamFile(fixtures / "sample.bam", batch_size=n(5))
    assert bam.read(batch_size=n(3), limit=n(7)).num_rows == 7
    assert len(bam.to_pandas(columns=np.array(["chrom"]), limit=n(2))) == 2
    assert bam.with_partitions(n(1), min_bytes=n(0)).partition(n(0)).num_partitions
    assert ox.discover(n(10)).scan_rows == 10
    vcf = ox.VcfFile(
        fixtures / "sample.vcf.gz",
        info_fields=np.array(["DP"]),
        samples=np.array(["NA12891"]),
        genotype_fields={"exclude": np.array(["GT"])},
    )
    assert vcf.samples == ["NA12891"]
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz", attributes=np.array(["ID"]))
    assert gff.attributes
    bw = ox.BigWigFile(fixtures / "sample.bw")
    assert bw.zoom(n(0)).batch_size
    assert bw.level_for(n(1000)) is None
    assert bw.level_for(np.float64(2 * bw.zoom_levels[0])) == 0
    assert (
        bw.level_for(n(2 * bw.zoom_levels[0]), min_records_per_bin=np.float32(2)) == 0
    )
    sig = {"chrom": ["c1"], "start": [0], "end": [5], "count": [2]}
    out = ox.rasterize(
        sig,
        grid=ox.grid(contigs=[("c1", n(10))], bin_size=n(2)),
        aggregates=np.array(["count"]),
    )
    assert out.num_rows > 0
    source = ox.io.LocalFile(fixtures / "sample.bam", block_size=n(4096), group=n(2))
    assert source.block_size == 4096


# Calls that the annotations refuse, because the runtime refuses them. Each
# ignore is a check: reportUnnecessaryTypeIgnoreComment makes it an error
# if pyright stops flagging the call.


def test_refused_columns_bare_str(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    with pytest.raises(TypeError, match="is not a list of columns"):
        bam.read(columns="chrom")  # pyright: ignore[reportArgumentType] -- wrong on purpose: a str is not a list of columns


def test_refused_a_tuple_that_is_not_one_interval(fixtures):
    # A tuple is always one interval (UR-O8). The types and the runtime
    # both refuse a tuple of strings; a collection is a list.
    bam = ox.BamFile(fixtures / "sample.bam")
    collection = "a collection of regions is a list, a table or a Region"
    with pytest.raises(TypeError, match=collection):
        bam.with_regions(("c1", "0", "10"))  # pyright: ignore[reportArgumentType] -- wrong on purpose: a tuple of strings is not an interval
    with pytest.raises(TypeError, match=collection):
        bam.with_regions(("chr1", "chr2"))  # pyright: ignore[reportArgumentType] -- wrong on purpose: a tuple is not a collection
    with pytest.raises(TypeError, match=collection):
        ox.union(("chr1", "chr2"))  # pyright: ignore[reportArgumentType] -- wrong on purpose: a tuple is not a collection
    # A tuple of intervals is not a collection either.
    pair = (("chr1", 0, 10), ("chr1", 5, 20))
    with pytest.raises(TypeError, match=collection):
        bam.with_regions(pair)  # pyright: ignore[reportArgumentType] -- wrong on purpose: a tuple is not a collection


def test_refused_to_polars_lazy_with_columns_or_limit(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam")
    with pytest.raises(TypeError, match="takes no columns"):
        bam.to_polars(lazy=True, columns=["chrom"])
    with pytest.raises(TypeError, match="takes no limit"):
        bam.to_polars(lazy=True, limit=3)


# typing.get_type_hints on oxbow's own signatures. The package imports the
# types of the optional libraries only under TYPE_CHECKING, so these are
# the only names that a signature's annotations miss at runtime; every
# oxbow name resolves (docs/python-api.md, "Type annotations"). The walk
# covers oxbow.typing too, with the methods of its Protocols.


def _public_functions():
    for module in (ox, oxbow.io, ot):
        for name in module.__all__:
            obj = getattr(module, name)
            if inspect.isfunction(obj):
                yield f"{module.__name__}.{name}", obj
            elif inspect.isclass(obj):
                for attr, value in vars(obj).items():
                    dunder = attr.startswith("__") and attr.endswith("__")
                    if attr.startswith("_") and not dunder:
                        continue
                    if isinstance(value, property):
                        value = value.fget
                    elif isinstance(value, (classmethod, staticmethod)):
                        value = value.__func__
                    # A dunder that a base class such as Protocol adds is
                    # not oxbow's.
                    if inspect.isfunction(value) and value.__module__.startswith(
                        "oxbow"
                    ):
                        yield f"{module.__name__}.{name}.{attr}", value


def _optional_library_names():
    dd = pytest.importorskip("dask.dataframe")
    duckdb = pytest.importorskip("duckdb")
    store = pytest.importorskip("obstore.store")
    return {
        "dd": dd,
        "duckdb": duckdb,
        "pd": pd,
        "pl": pl,
        "AbstractFileSystem": fsspec.AbstractFileSystem,
        "ObjectStore": store.ObjectStore,
    }


def test_get_type_hints_on_oxbow_signatures_misses_only_optional_library_names():
    names = _optional_library_names()
    functions = list(_public_functions())
    assert len(functions) > 100
    missed = set()
    resolved = 0
    for qualname, f in functions:
        # Given the optional libraries' names, every signature resolves.
        typing.get_type_hints(f, localns=names)
        try:
            typing.get_type_hints(f)
        except NameError as e:
            assert e.name in names, (qualname, e.name)
            missed.add(e.name)
        else:
            resolved += 1
    # Without them, the signatures that name an optional library's type do
    # not resolve: the behavior is documented, not an accident.
    assert {"pd", "pl", "dd", "duckdb"} <= missed
    # Most signatures name no such type, and resolve as they are.
    assert resolved > len(functions) // 2


class _MemoryviewReader:
    """A user's source whose read_ranges returns memoryviews."""

    def __init__(self, data: bytes) -> None:
        self.data = memoryview(data)
        self.size = len(data)

    def read_ranges(
        self, ranges: typing.Sequence[tuple[int, int]], /
    ) -> list[memoryview]:
        return [self.data[s:e] for s, e in ranges]


def test_a_source_of_memoryviews_type_checks_and_reads(fixtures: Path):
    # pyright checks that the class is a SourceLike; the read checks that the
    # binding takes its buffers.
    source: ot.SourceLike = _MemoryviewReader((fixtures / "sample.bam").read_bytes())
    index = oxbow.io.Bytes((fixtures / "sample.bam.bai").read_bytes())
    got = ox.BamFile(source, index=index).read()
    assert got.num_rows == ox.BamFile(fixtures / "sample.bam").read().num_rows


def test_a_range_function_of_memoryviews_type_checks_and_reads(fixtures: Path):
    # pyright checks that a function answering memoryviews is a RangeFunction;
    # the read checks that the binding and the length check take them.
    data = memoryview((fixtures / "sample.bam").read_bytes())
    source = oxbow.io.RangeFunction(lambda s, e: data[s:e], size=len(data))
    index = oxbow.io.Bytes((fixtures / "sample.bam.bai").read_bytes())
    got = ox.BamFile(source, index=index).read()
    assert got.num_rows == ox.BamFile(fixtures / "sample.bam").read().num_rows
    # A short answer is still refused when the size is given.
    short = oxbow.io.RangeFunction(lambda s, e: data[s : e - 1], size=len(data))
    with pytest.raises(ValueError):
        ox.BamFile(short, index=index).read()
