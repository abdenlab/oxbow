#!/usr/bin/env sh
# Check the Python package's types. Runs from python/oxbow/, in its venv:
#
#   pyright    pyright over what [tool.pyright] in python/oxbow/pyproject.toml
#              includes (oxbow/ and tests/), with 0 errors: standard
#              mode, strict mode for the files its strict list names
#              (the ratchet), and four reportOptional* rules off for
#              tests/ (the reason is in pyproject.toml)
#   verifytypes
#              pyright --verifytypes oxbow --ignoreexternal: the share of
#              the public API whose types are known, which must be at
#              least THRESHOLD percent (below). The score depends on the
#              pyright version, which python/oxbow/pyproject.toml pins; a bump
#              re-measures it.
#   stubtest   python -m mypy.stubtest oxbow._core, which checks the
#              hand-written stub oxbow/_core.pyi against the built
#              extension, with the reasons in stubtest-allowlist.txt
#
# Optional imports and untyped libraries:
# - pyarrow is checked against pyarrow-stubs (the typecheck group). Where
#   the stubs are wrong, the line has a "# pyright: ignore[rule]" with the
#   reason; there is no blanket ignore.
# - The optional libraries that ship types (polars, dask, duckdb, obstore)
#   or have stubs (pandas) are installed for the check, so their imports
#   resolve. fsspec is untyped: its values are Unknown, which standard
#   mode accepts.
# - A type from an optional library is imported for an annotation only
#   under "if TYPE_CHECKING:", so the library is still imported only when
#   the method that needs it runs.
# - oxbow_datafusion is built from python/oxbow-datafusion and is not in
#   this venv: its one import has a targeted reportMissingImports ignore.
#
# Each check runs even when an earlier one fails. Prints one line per
# check and exits 1 if any failed.
#   scripts/check-types.sh
#
# The tools are in the dev and typecheck dependency groups of
# python/oxbow/pyproject.toml. The script installs nothing. To install them
# without rebuilding the extension, from python/oxbow/:
#   uv sync --inexact --no-install-project --group dev --group typecheck
# After a change to the binding (python/oxbow/src), rebuild it, which
# also installs the default groups:
#   uv sync --reinstall-package oxbow
set -eu
cd "$(dirname "$0")/../python/oxbow"

# The lowest verifytypes score that passes, in percent: the score reached.
THRESHOLD=100.0

# Stop the pyright wrapper from asking PyPI for a newer version each run.
export PYRIGHT_PYTHON_IGNORE_WARNINGS=1

if ! uv run --no-sync python -c '
import importlib.metadata as m
import mypy.stubtest, pyright
m.version("pyarrow-stubs")
' >/dev/null 2>&1; then
  echo "types: the type-checking tools are not installed; from python/oxbow/ run"
  echo "  uv sync --inexact --no-install-project --group dev --group typecheck"
  exit 1
fi

bad=0
check() { # name, command...
  name=$1
  shift
  if out=$("$@" 2>&1); then
    echo "$name: ok"
  else
    printf '%s\n' "$out"
    echo "$name: FAILED"
    bad=1
  fi
}

check pyright uv run --no-sync pyright

# pyright exits 1 whenever the score is below 100%, so the score is read
# from its JSON report, not from the exit code.
report=$(uv run --no-sync pyright --verifytypes oxbow --ignoreexternal \
  --outputjson 2>/dev/null || true)
if line=$(printf '%s' "$report" | uv run --no-sync python -c '
import json, sys
c = json.load(sys.stdin)["typeCompleteness"]
n = c["exportedSymbolCounts"]
known, ambiguous = n["withKnownType"], n["withAmbiguousType"]
unknown = n["withUnknownType"]
score = 100 * c["completenessScore"]
print(
    f"{score:.1f}%: {known} known, {ambiguous} ambiguous, {unknown} unknown;"
    f" threshold {sys.argv[1]}%"
)
for s in c["symbols"]:
    if not s["isTypeKnown"]:
        print("  unknown:", s["name"], file=sys.stderr)
sys.exit(score + 1e-9 < float(sys.argv[1]))
' "$THRESHOLD" 2>&1); then
  echo "verifytypes: ok ($line)"
else
  printf '%s\n' "$line"
  echo "verifytypes: FAILED"
  bad=1
fi
check stubtest uv run --no-sync python -m mypy.stubtest oxbow._core \
  --allowlist stubtest-allowlist.txt

exit "$bad"
