"""The package's public names: what ``oxbow`` and ``oxbow.io`` export."""

import copy
import importlib
import pickle

import pyarrow as pa
import pytest

import oxbow as ox


def test_a_list_of_regions_has_no_name_of_its_own():
    # with_regions reads a list as a union; there is no collection type.
    assert not hasattr(ox, "regions")
    assert not hasattr(ox, "Regions")
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module("oxbow.regions")


def test_unplaced_and_discover_are_exported():
    assert "Unplaced" in ox.__all__
    assert "Discover" in ox.__all__
    assert isinstance(ox.unplaced(), ox.Unplaced)
    assert isinstance(ox.discover(5), ox.Discover)


def test_the_grid_is_exported():
    # The grid, and the two functions that make one.
    assert {"Grid", "grid", "disjoin"} <= set(ox.__all__)
    assert ox.Grid is type(ox.grid(contigs=[("c", 10)], bins=1))


def test_every_name_in_all_exists():
    for name in ox.__all__:
        assert hasattr(ox, name), name


def test_star_import_leaves_builtins_alone():
    namespace: dict = {}
    exec("from oxbow import *", namespace)  # noqa: S102
    assert "filter" not in namespace
    assert "slice" not in namespace
    assert "rasterize" in namespace
    assert "filter" not in ox.__all__
    assert "slice" not in ox.__all__


def test_filter_and_slice_stay_reachable():
    table = pa.table({"x": [1, 2, 3]})
    assert ox.filter(table, "x > 1").num_rows == 2
    assert callable(ox.slice)


@pytest.mark.parametrize(
    "args", [([("c1", 0, 5)],), ("chr1",), ()], ids=["list", "str", "none"]
)
def test_region_cannot_be_constructed(args):
    with pytest.raises(TypeError, match=r"ox\.union"):
        ox.Region(*args)


def test_region_is_a_type():
    region = ox.union(("c1", 0, 5), ("c1", 5, 10))
    assert isinstance(region, ox.Region)
    assert region == ox.union(("c1", 0, 10))


def test_region_copies_and_pickles():
    region = ox.union(("c1", 0, 5), ("c2", 3, None))
    assert copy.copy(region) == region
    assert copy.deepcopy(region) == region
    again = pickle.loads(pickle.dumps(region))
    assert again == region
    assert isinstance(again, ox.Region)


IO_ALL = {
    "Source",
    "LocalFile",
    "Bytes",
    "FileLike",
    "FsspecFile",
    "ObstoreFile",
    "Opener",
    "RangeFunction",
    "as_source",
}


def test_io_all():
    assert set(ox.io.__all__) == IO_ALL
    for name in ox.io.__all__:
        assert hasattr(ox.io, name), name
    assert not hasattr(ox.io, "open_file")
    assert not hasattr(ox.io, "drive")


def test_core_names_report_their_module():
    # The binding's classes and functions say they live in
    # oxbow._core, so that their reprs and the stub agree with the runtime.
    from oxbow import _core

    names = [n for n in _core.__all__ if n != "__version__"]
    assert names
    for name in names:
        assert getattr(_core, name).__module__ == "oxbow._core", name
