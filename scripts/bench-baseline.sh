#!/usr/bin/env sh
# Build the wasm of another commit into js/bench/baseline, for
# js/bench/run.mjs to compare against. The baseline must speak
# the same kernel request as the current code.
#   scripts/bench-baseline.sh <git ref>
set -eu
cd "$(dirname "$0")/.."
REF=${1:?usage: scripts/bench-baseline.sh <git ref>}
ROOT=$(pwd)
WT=$(mktemp -d)
OUT="$ROOT/js/bench/baseline"
git worktree add -q "$WT" "$REF"
trap 'git worktree remove --force "$WT"' EXIT
CRATE=oxbow-wasm
(cd "$WT" && CARGO_TARGET_DIR="$ROOT/target/baseline" cargo build --release --target wasm32-unknown-unknown -p "$CRATE")
mkdir -p "$OUT"
wasm-bindgen --target web --out-name oxbow_wasm --out-dir "$OUT" "$ROOT/target/baseline/wasm32-unknown-unknown/release/$(echo "$CRATE" | tr - _).wasm"
cd js && npx wasm-opt -Os --enable-bulk-memory --enable-nontrapping-float-to-int -o "$OUT/oxbow_wasm_bg.wasm" "$OUT/oxbow_wasm_bg.wasm"
echo "baseline: $REF -> $OUT"
