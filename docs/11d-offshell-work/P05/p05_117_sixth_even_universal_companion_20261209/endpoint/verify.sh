#!/bin/sh
set -eu
root=$(git rev-parse --show-toplevel)
cd "$root"
p=docs/11d-offshell-work/P05
d=$p/p05_117_sixth_even_universal_companion_20261209/endpoint
shasum -a 256 -c "$d/INPUTS.sha256"
scratch=$(mktemp -d)
rustc --edition=2021 -O -C overflow-checks=yes "$d/check.rs" -o "$scratch/check"
"$scratch/check" results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin "$p/p05_117_kinetic_test_20261209/frame/selected-opposite-v2.json" > "$scratch/check.log"
cmp "$scratch/check.log" "$d/check.log"
