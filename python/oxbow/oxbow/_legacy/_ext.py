"""The compiled part of the 0.8 engine, which is a submodule of ``_core``."""

from oxbow import _core

globals().update(
    {k: v for k, v in vars(_core._legacy).items() if k != "__name__" and k != "__doc__"}
)
