"""The functions of oxbow 0.8: they warn, name their replacement and work."""

import subprocess
import sys

import pytest

import oxbow as ox
from oxbow import _deprecated


@pytest.mark.parametrize("name", sorted(_deprecated.REPLACED))
def test_each_function_warns_and_names_a_class(name):
    with pytest.warns(FutureWarning, match=f"use oxbow.{_deprecated.REPLACED[name]}"):
        assert callable(getattr(ox, name))
    assert hasattr(ox, _deprecated.REPLACED[name])


def test_the_two_engines_read_the_same_records(fixtures):
    with pytest.warns(FutureWarning):
        old = ox.from_bam(fixtures / "sample.bam").to_polars()  # pyright: ignore[reportAttributeAccessIssue] -- deprecated
    new = ox.BamFile(fixtures / "sample.bam").read()
    assert old["qname"].to_list() == new.column("name").to_pylist()
    # The old positions are 1-based.
    starts = new.column("start").to_pylist()
    assert old["pos"].to_list() == [None if s is None else s + 1 for s in starts]


def test_an_unknown_name_is_an_attribute_error():
    with pytest.raises(AttributeError, match="no attribute 'from_nothing'"):
        ox.from_nothing  # noqa: B018  # pyright: ignore[reportAttributeAccessIssue] -- tested


def _python(code: str) -> str:
    done = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    return done.stdout + done.stderr


def test_importing_oxbow_does_not_load_the_old_engine():
    code = "import sys, oxbow; print([m for m in sys.modules if 'legacy' in m])"
    assert _python(code).strip() == "[]"


@pytest.mark.parametrize("name", ["core", "arrow"])
def test_the_old_modules_still_import(name):
    member = {"core": "DataSource", "arrow": "BatchReaderDataset"}[name]
    out = _python(f"from oxbow.{name} import {member}; print({member}.__name__)")
    assert member in out
    assert "FutureWarning" in out
