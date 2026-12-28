import inspect
import pathlib

import pytest
from .wiretap import WireTap


@pytest.fixture
def wiretap():
    def wrapper(target) -> WireTap:
        wiretap = WireTap()
        for cls in inspect.getmro(target):
            for name, _ in inspect.getmembers(
                cls,
                predicate=(
                    lambda x: (
                        inspect.isfunction(x)
                        or inspect.ismethod(x)
                        or isinstance(x, property)
                    )
                ),
            ):
                if name == "__class__":
                    continue
                else:
                    wiretap.spy(cls, name)
        return wiretap

    yield wrapper


@pytest.fixture(autouse=True)
def in_this_directory(monkeypatch):
    """The tests name their files relative to this directory."""
    monkeypatch.chdir(pathlib.Path(__file__).parent)
