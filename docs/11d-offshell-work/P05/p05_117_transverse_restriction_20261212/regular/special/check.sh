#!/bin/sh
set -eu
cd "$(dirname "$0")"
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
s=../../../p05_117_vertex_exact_thresholds_20261209/D_eta-single117-equation.json.gz
test "$(shasum -a 256 "$s" | cut -d' ' -f1)" = 8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796
test "$(shasum -a 256 "$g" | cut -d' ' -f1)" = 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b
t=$(mktemp -d)
trap 'rm -f "$t/raw" "$t/test" "$t/out"; rmdir "$t"' EXIT
gzip -dc "$s" > "$t/raw"
for module in support verify; do
 rustc --edition 2021 -C overflow-checks=yes -O "$module.rs" -o "$t/test"
 "$t/test" "$g" < "$t/raw" > "$t/out"
 case "$module" in
  support) diff -u support.log "$t/out";;
  verify) diff -u audit.log "$t/out";;
 esac
done
