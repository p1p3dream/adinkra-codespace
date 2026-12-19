#!/bin/sh
# Check receipts, independent arithmetic and structural controls only.
set -eu
D=$(cd "$(dirname "$0")" && pwd); B=$(dirname "$D"); ROOT=$(git -C "$D" rev-parse --show-toplevel)
T=$(mktemp -d); export CARGO_TARGET_DIR="$T/build"
cd "$D"; shasum -a 256 -c PACKAGE.sha256 >"$T/package-check.log"
cd "$D/sixth-test"
cargo run --quiet --offline --locked --release --bin seal -- "$D/fifth-cayley/result.json" "$B/p05_117_quartic_signed_edge_20261209/source/grade8/cayley.log" >"$T/decision"
cmp "$T/decision" "$D/sixth-test/decision.json"
cd "$D/sixth-independent"
cargo run --quiet --offline --locked --release -- "$D/sixth-test/grid.tsv" "$D/sixth-test/weights.tsv" "$D/sixth-test/n0.jsonl" "$D/fifth-cayley/result.json" "$B/p05_117_quartic_signed_edge_20261209/source/grade8/cayley.log" "$B/p05_117_overlap_sector_first_jet_20261209/projectors/projectors.json" "$B/p05_117_cubic_ward_correction_20261209/independent/correction.tsv.K64.tsv" >"$T/independent"
cmp "$T/independent" "$D/sixth-independent/audit.json"
cd "$D/sixth-boundary"
cargo run --quiet --offline --locked --release -- "$ROOT/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin" "$D/sixth-boundary/omega-native.tsv" "$T/decision" "$T/boundary" > "$T/coherence.log"
cmp "$T/boundary" "$D/sixth-boundary/receipt.json"
printf 'PASS: checked package, literal δ^5 decision, restricted cubature, full projected signed boundary and next coherence. Verification log: %s\n' "$T"
