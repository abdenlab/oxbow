"""The public docstrings follow the numpydoc layout.

numpydoc validates every public function, method, property and class of
``oxbow``, ``oxbow.kernel``, ``oxbow.io`` and ``oxbow.typing``. The checks
are listed in ``CHECKS`` with the reason for each. Every exemption is listed
in ``EXEMPT`` with its reason, and a test fails when an exemption is no
longer needed.

Modules are not targets. numpydoc's checks are written for functions and
classes, and a module docstring with a heading of its own would be reported
as an unknown section (GL06).
"""

from __future__ import annotations

import inspect
import re
import textwrap
import types
import typing
from collections.abc import Callable, Iterator

import pytest
from numpydoc.docscrape import get_doc_object
from numpydoc.validate import Validator, validate

import oxbow
import oxbow.io
import oxbow.kernel
import oxbow.typing

# The numpydoc checks that are applied, each with the reason it is applied.
CHECKS: dict[str, str] = {
    # Layout. help() and any API reference generator rely on it.
    "GL01": "the text starts on the line after the opening quotes",
    "GL02": "the closing quotes are on a line of their own",
    "GL03": "no two blank lines in a row",
    "GL05": "tabs are not used for indentation",
    "GL06": "every section has a known name",
    "GL07": "the sections are in the standard order",
    "GL08": "every target has a docstring",
    "GL09": "the deprecation warning comes right after the summary",
    "GL10": "a reST directive has two colons",
    # Summary. A member listing shows the first line.
    "SS01": "there is a summary",
    "SS02": "the summary starts with a capital letter",
    "SS03": "the summary ends with a period",
    "SS04": "the summary has no leading whitespace",
    "SS05": "a function's summary is in the imperative mood",
    "SS06": "the summary fits on one line",
    # Parameters. The documented parameters match the signature, in order.
    "PR01": "every parameter of the signature is documented",
    "PR02": "every documented parameter is in the signature",
    "PR03": "the parameters are documented in the order of the signature",
    "PR04": "each parameter has a type",
    "PR05": "a parameter type does not end with a period",
    "PR06": "a parameter type uses the short names (bool, int, str)",
    "PR07": "each parameter has a description",
    "PR08": "a parameter description starts with a capital letter",
    "PR09": "a parameter description ends with a period",
    "PR10": "a colon separating a name from its type has a space before it",
    # Returns. These also catch a section folded into Parameters.
    "RT01": "a function that returns a value has a Returns section",
    "RT02": "an unnamed return value is given by its type alone",
    "RT03": "the return value has a description",
    "RT04": "the return description starts with a capital letter",
    "RT05": "the return description ends with a period",
    # Yields. No generator is public today, and this keeps it so.
    "YD01": "a generator has a Yields section",
    # See Also. An existing entry is well formed.
    "SA02": "a See Also description ends with a period",
    "SA03": "a See Also description starts with a capital letter",
    "SA04": "a See Also entry has a description",
}
# Left out, on purpose:
# - ES01 (extended summary): many one-line members need none.
# - SA01 (See Also required) and EX01 (Examples required): most members need
#   neither.

# The classes whose constructor is not public, so they document no
# constructor parameters. Each is made by something else.
_NO_PUBLIC_CONSTRUCTOR = {
    "oxbow.DataSource": "the base of the readers; a reader is made by a format's class",
    "oxbow.Region": "made by ox.union",
    "oxbow.BbiZoom": "made by BigWigFile.zoom and BigBedFile.zoom",
    "oxbow.Partition": "made by with_partitions and partition",
    "oxbow.Grid": "made by ox.grid and ox.disjoin",
}

# (target, code): reason. Every entry must still fail, so the list cannot go
# stale (test_exemptions_are_needed).
EXEMPT: dict[tuple[str, str], str] = {
    (target, "PR01"): reason for target, reason in _NO_PUBLIC_CONSTRUCTOR.items()
}


class _Validator(Validator):
    """A Validator that does not count a ``*args`` typed ``Never``.

    ``scan`` and ``read`` take ``*args: Never`` only to refuse a positional
    region with a clear message. It is not a parameter a caller passes.
    """

    def __init__(self, obj_name: str) -> None:
        super().__init__(get_doc_object(Validator._load_obj(obj_name)))

    @property
    def signature_parameters(self) -> tuple[str, ...]:
        params: tuple[str, ...] = super().signature_parameters
        if not inspect.isfunction(self.obj):
            return params
        # The annotations are strings (``from __future__ import annotations``),
        # and some name types imported only under TYPE_CHECKING, so they are
        # compared as written instead of evaluated.
        sig = inspect.signature(self.obj)
        never = {
            f"*{name}"
            for name, p in sig.parameters.items()
            if p.kind is inspect.Parameter.VAR_POSITIONAL
            and p.annotation in (typing.Never, "Never", "typing.Never")
        }
        return tuple(p for p in params if p not in never)


def _is_member(value: object) -> bool:
    return isinstance(value, (property, types.FunctionType, staticmethod, classmethod))


def _defined_in_oxbow(obj: object) -> bool:
    return (getattr(obj, "__module__", None) or "").startswith("oxbow")


def _collect() -> dict[int, tuple[str, object, type | None]]:
    """Map each target object to its path, itself and its class.

    Each object is validated once, under the path of the first public class
    that defines or inherits it from a private ``oxbow`` base.
    """
    targets: dict[int, tuple[str, object, type | None]] = {}

    def add(path: str, obj: object, owner: type | None) -> None:
        targets.setdefault(id(obj), (path, obj, owner))

    def walk(module: types.ModuleType, names: list[str]) -> None:
        for name in names:
            obj = getattr(module, name)
            # Type aliases are neither functions nor classes. Their
            # docstrings exist only in the source.
            if not (inspect.isclass(obj) or inspect.isfunction(obj)):
                continue
            if not _defined_in_oxbow(obj):
                continue
            path = f"{module.__name__}.{name}"
            add(path, obj, None)
            if not inspect.isclass(obj):
                continue
            for attr, value in vars(obj).items():
                if not attr.startswith("_") and _is_member(value):
                    add(f"{path}.{attr}", value, obj)
            for base in obj.__mro__[1:]:
                if _defined_in_oxbow(base) and base.__name__.startswith("_"):
                    for attr, value in vars(base).items():
                        if not attr.startswith("_") and _is_member(value):
                            add(f"{path}.{attr}", value, obj)

    public = [n for n in dir(oxbow) if not n.startswith("_")]
    walk(oxbow, sorted(public))
    kernel = [n for n in dir(oxbow.kernel) if not n.startswith("_")]
    walk(oxbow.kernel, sorted(kernel))
    walk(oxbow.io, list(oxbow.io.__all__))
    walk(oxbow.typing, list(oxbow.typing.__all__))
    return targets


_TARGETS = _collect()
_PATHS = {id(obj): path for path, obj, _ in _TARGETS.values()}


def _inherits_doc(obj: object, owner: type | None, path: str) -> bool:
    """Whether a member without a docstring overrides a documented target.

    help() and inspect.getdoc show the docstring of the overridden member, so
    the override needs none of its own.
    """
    if owner is None:
        return False
    name = path.rsplit(".", 1)[1]
    for base in owner.__mro__[1:]:
        value = vars(base).get(name)
        if value is not None and value.__doc__ and id(value) in _PATHS:
            return True
    return False


def _is_protocol_or_typeddict(obj: object) -> bool:
    return inspect.isclass(obj) and (
        bool(getattr(obj, "_is_protocol", False)) or typing.is_typeddict(obj)
    )


def _errors(path: str, obj: object, owner: type | None) -> Iterator[str]:
    result = validate(path, validator_cls=_Validator)
    for code, message in result["errors"]:
        if code not in CHECKS:
            continue
        if code == "GL08" and _inherits_doc(obj, owner, path):
            continue
        # A Protocol or a TypedDict is not constructed with arguments.
        if code == "PR01" and _is_protocol_or_typeddict(obj):
            continue
        yield f"{code} {message}"


def _cases() -> list[tuple[str, object, type | None]]:
    return sorted(_TARGETS.values(), key=lambda t: t[0])


@pytest.mark.parametrize(
    ("path", "obj", "owner"), _cases(), ids=[t[0] for t in _cases()]
)
def test_numpydoc(path: str, obj: object, owner: type | None) -> None:
    errors = [e for e in _errors(path, obj, owner) if (path, e[:4]) not in EXEMPT]
    assert not errors, f"{path}:\n  " + "\n  ".join(errors)


def test_targets_found() -> None:
    # A guard against a collector that silently finds nothing.
    paths = {path for path, _, _ in _TARGETS.values()}
    assert "oxbow.BamFile" in paths
    assert "oxbow.DataSource.scan" in paths
    assert "oxbow.rasterize" in paths
    assert "oxbow.io.as_source" in paths
    assert "oxbow.typing.SeekableReader.read" in paths
    assert len(paths) > 100


def test_exemptions_are_needed() -> None:
    by_path = {path: (obj, owner) for path, obj, owner in _TARGETS.values()}
    stale = []
    for path, code in EXEMPT:
        assert path in by_path, f"exempt target {path} is not a target"
        obj, owner = by_path[path]
        codes = {e[:4] for e in _errors(path, obj, owner)}
        if code not in codes:
            stale.append(f"{path} {code}")
    assert not stale, "exemptions no longer needed: " + ", ".join(stale)


# Shared text. The reader classes keep their own copies of
# the parameters they share, so that each docstring is complete in an
# editor and in help(). These tests hold the copies equal. A shared
# parameter's first paragraph is the shared text, and a second paragraph,
# if any, holds what is specific to one format.

_READERS = sorted(
    (
        obj
        for name in dir(oxbow)
        if not name.startswith("_")
        and inspect.isclass(obj := getattr(oxbow, name))
        and issubclass(obj, oxbow.DataSource)
        and obj is not oxbow.DataSource
    ),
    key=lambda c: c.__name__,
)

# parameter: (reason, {excluded class: reason}). The group of a parameter
# is every reader class whose signature has it, apart from the exclusions.
SHARED: dict[str, tuple[str, dict[type, str]]] = {
    "source": ("every reader takes its file in the same forms", {}),
    "coords": ("the coordinate conventions are the same in every format", {}),
    "batch_size": (
        "every row reader has the same default and meaning",
        {
            oxbow.FastaFile: "a FASTA record can be a whole chromosome, so the default is 1"
        },
    ),
    "index": (
        "the tabix and CSI lookup is the same for every text format",
        {
            oxbow.BamFile: "a BAI or CSI index, with its own lookup",
            oxbow.BcfFile: "a CSI index only",
            oxbow.CramFile: "a CRAI index",
            oxbow.FastaFile: "a .fai index",
        },
    ),
    "tags": ("SAM, BAM and CRAM read tags the same way", {}),
    "info_fields": ("VCF and BCF read INFO the same way", {}),
    "samples": ("VCF and BCF read samples the same way", {}),
    "genotype_fields": ("VCF and BCF read FORMAT the same way", {}),
    "genotype_layout": ("VCF and BCF lay genotypes out the same way", {}),
    "attributes": ("GFF and GTF read attributes the same way", {}),
}

# The method parameters that are copied between the read methods.
_READ_METHODS = [
    oxbow.DataSource.scan,
    oxbow.DataSource.read,
    oxbow.DataSource.to_pandas,
    oxbow.DataSource.to_polars,
    oxbow.DataSource.to_dask,
    oxbow.CramFile.scan,
]
SHARED_METHOD_PARAMETERS = ("columns", "batch_size", "limit")

# The paragraph on the index, in the Notes of the classes it fits.
INDEX_PARAGRAPH = (
    "With an index, a read of a region fetches only the parts of the file "
    "that hold the region, and :meth:`with_partitions` splits a read where "
    "the index allows. Without an index, a read of a region scans the whole "
    "file, and :meth:`with_regions` warns. A read without an index has one "
    "partition. :attr:`has_index` says whether an index is in use. "
    ":meth:`with_regions` gives the rule for contigs that the file does not "
    "list."
)
INDEX_PARAGRAPH_CLASSES = {
    oxbow.SamFile,
    oxbow.BamFile,
    oxbow.VcfFile,
    oxbow.BcfFile,
    oxbow.BedFile,
    oxbow.GffFile,
    oxbow.GtfFile,
    oxbow.IntervalFile,
}
# The sentence on has_index, in every class that takes an index.
HAS_INDEX_LINE = ":attr:`has_index` says whether an index is in use."


def _normalized(text: str) -> str:
    return " ".join(text.split())


def _parameters(obj: object) -> dict[str, tuple[str, str]]:
    """Each documented parameter's type line and first paragraph."""
    out = {}
    for p in get_doc_object(obj)["Parameters"]:
        lines = list(p.desc)
        first = lines[: lines.index("")] if "" in lines else lines
        out[p.name] = (p.type, _normalized(" ".join(first)))
    return out


def _signature_has(obj: Callable[..., object], name: str) -> bool:
    return name in inspect.signature(obj).parameters


def _disagreements(name: str, documented: dict[str, dict]) -> list[str]:
    """A message for each copy of ``name`` that differs from the first."""
    import difflib

    (first, (type_, text)), *rest = documented.items()
    out = []
    for other, (other_type, other_text) in rest:
        if other_type != type_:
            out.append(
                f"{name}: type of {other} is {other_type!r}, of {first} {type_!r}"
            )
        if other_text != text:
            diff = "\n".join(
                difflib.unified_diff(
                    textwrap.wrap(text),
                    textwrap.wrap(other_text),
                    first,
                    other,
                    lineterm="",
                )
            )
            out.append(f"{name}: first paragraph of {other} differs:\n{diff}")
    return out


def test_readers_found() -> None:
    assert oxbow.BamFile in _READERS and oxbow.BbiZoom in _READERS
    assert len(_READERS) == 14


@pytest.mark.parametrize("name", sorted(SHARED))
def test_shared_text_agrees(name: str) -> None:
    _, excluded = SHARED[name]
    having = [c for c in _READERS if _signature_has(c, name)]
    for cls in excluded:
        assert cls in having, f"{cls.__name__} is excluded from {name}, which it lacks"
    group = [c for c in having if c not in excluded]
    assert len(group) >= 2, f"{name} is shared by {len(group)} class"
    documented = {}
    for cls in group:
        params = _parameters(cls)
        assert name in params, f"{cls.__name__} does not document {name}"
        documented[cls.__name__] = params[name]
    errors = _disagreements(name, documented)
    assert not errors, "\n".join(errors)


@pytest.mark.parametrize("name", SHARED_METHOD_PARAMETERS)
def test_shared_method_text_agrees(name: str) -> None:
    documented = {}
    for method in _READ_METHODS:
        if _signature_has(method, name):
            documented[method.__qualname__] = _parameters(method)[name]
    assert len(documented) >= 2
    errors = _disagreements(name, documented)
    assert not errors, "\n".join(errors)


def _notes(cls: type) -> str:
    return _normalized("\n".join(get_doc_object(cls)["Notes"]))


def test_index_paragraph() -> None:
    having = {c for c in _READERS if INDEX_PARAGRAPH in _notes(c)}
    assert having == INDEX_PARAGRAPH_CLASSES, sorted(c.__name__ for c in having)


def test_has_index_line() -> None:
    taking = {c for c in _READERS if _signature_has(c, "index")}
    having = {c for c in _READERS if HAS_INDEX_LINE in _notes(c)}
    assert having == taking, (
        sorted(c.__name__ for c in having),
        sorted(c.__name__ for c in taking),
    )
    assert len(taking) == 10


# Internals. A public docstring is read in help(), and
# describes what a user can rely on. It names no private member, no part of
# the implementation, and no file of the source repository. Each pattern is
# listed with its reason.
INTERNALS: dict[str, str] = {
    # One underscore and a letter. Dunder names such as ``__arrow_c_stream__``
    # and ``__all__`` are public protocol, and are allowed.
    r"``_[A-Za-z]": "a private name",
    r"\b_core\b": "the extension module",
    r"\bthe core\b|\bcore's\b": "the implementation behind the binding",
    r"(?<![\w/.])(docs|crates)/": "a file of the source repository, which is not installed",
}

# (path, pattern): reason. Every entry must still match
# (test_internals_exemptions_are_needed).
INTERNALS_ALLOWED: dict[tuple[str, str], str] = {}


def _public_docstrings() -> list[tuple[str, str]]:
    out = [
        (module.__name__, module.__doc__ or "")
        for module in (oxbow, oxbow.kernel, oxbow.io, oxbow.typing)
    ]
    for path, obj, _ in _cases():
        out.append((path, inspect.getdoc(obj) or ""))
    return out


def _internals(path: str, doc: str) -> Iterator[tuple[str, str]]:
    for pattern, reason in INTERNALS.items():
        if (path, pattern) in INTERNALS_ALLOWED:
            continue
        for line in doc.splitlines():
            if re.search(pattern, line):
                yield reason, line.strip()


def test_no_internals_in_public_docstrings() -> None:
    found = [
        f"{path}: {reason}: {line}"
        for path, doc in _public_docstrings()
        for reason, line in _internals(path, doc)
    ]
    assert not found, "\n".join(found)


def test_internals_exemptions_are_needed() -> None:
    docs = dict(_public_docstrings())
    stale = [
        f"{path} {pattern}"
        for path, pattern in INTERNALS_ALLOWED
        if not re.search(pattern, docs[path])
    ]
    assert not stale, "exemptions no longer needed: " + ", ".join(stale)
