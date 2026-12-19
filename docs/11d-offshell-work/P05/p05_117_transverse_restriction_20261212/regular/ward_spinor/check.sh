#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c decision.sha256
shasum -a 256 -c audit.sha256
out=$(mktemp -d)
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-${TMPDIR:-/tmp}/p05-ward-spinor-build}"
cargo build --offline --locked --release
tool="$CARGO_TARGET_DIR/release/spinor-ward"
"$tool" source >"$out/source"
diff -u source.log "$out/source"
if [ "${1:-}" = replay ]; then
    w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
    seed=../../../p05_117_vertex_exact_thresholds_20261209/D_eta-single117-equation.json.gz
    "$tool" "$w" "$seed" 65521 252 250 249 246 245 >"$out/rows"
    diff -u rows.log "$out/rows"
    "$tool" "$w" "$seed" verify >"$out/audit"
    diff -u audit.log "$out/audit"
    rm -f "$out/rows" "$out/audit"
fi
rm -f "$out/source"
rmdir "$out"
