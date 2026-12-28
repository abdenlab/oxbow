"""Deprecated: the ``oxbow.arrow`` module of oxbow 0.8."""

from typing import TYPE_CHECKING

from . import _deprecated

_module = _deprecated.module("arrow")

if not TYPE_CHECKING:

    def __getattr__(name):
        return getattr(_module, name)


def __dir__() -> list[str]:
    return dir(_module)
