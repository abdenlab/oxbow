#!/usr/bin/env sh
# Build the wasm module and JS bindings into js. Requires
# wasm-bindgen-cli matching the wasm-bindgen crate version, and `npm install`
# in js/ (for wasm-opt).
set -eu
cd "$(dirname "$0")/.."
cargo build --release --target wasm32-unknown-unknown -p oxbow-wasm
W=target/wasm32-unknown-unknown/release/oxbow_wasm.wasm
OUT=js
wasm-bindgen --target web --out-dir "$OUT/wasm" "$W"
cd js; npx wasm-opt -Os --enable-bulk-memory --enable-nontrapping-float-to-int \
   -o wasm/oxbow_wasm_bg.wasm wasm/oxbow_wasm_bg.wasm
# Size is tracked, not chased: raw, and as served (gzip; brotli when the
# CLI is installed). Act on a jump, not on a drift.
B="wasm/oxbow_wasm_bg.wasm"
printf 'wasm: %s bytes raw, %s gzip' "$(wc -c < "$B" | tr -d ' ')" "$(gzip -9 -c "$B" | wc -c | tr -d ' ')"
if command -v brotli >/dev/null 2>&1; then printf ', %s brotli' "$(brotli -c -q 11 "$B" | wc -c | tr -d ' ')"; fi
printf '\n'
