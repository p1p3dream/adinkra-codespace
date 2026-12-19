#!/bin/sh
set -eu
here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
root=$(git -C "$here" rev-parse --show-toplevel)
cd "$here"
shasum -a 256 -c SHA256SUMS
work=$(mktemp -d)
trap 'rmdir "$work" 2>/dev/null || true' EXIT
gamma="$root/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
export CARGO_TARGET_DIR="$work/target"
cargo run --locked --release --bin p05-source-audit -- inputs/tables.json inputs/literal-root-controls.tsv "$gamma" > "$work/extended-receipt.json"
cmp extended-receipt.json "$work/extended-receipt.json"
tar -xzf inputs/sector-proofs.tar.gz -C "$work"
cargo run --locked --release --bin support_check -- inputs/tables.json inputs/sector-pins.tsv "$work/sectors" > "$work/support-receipt.json"
cmp support-receipt.json "$work/support-receipt.json"
printf 'Exact Ward and archived mask checks matched; scratch: %s\n' "$work"
