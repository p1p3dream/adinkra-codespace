#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
(cd ../spin8 && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) > /dev/null
(cd "$w" && shasum -a 256 -c PACKAGE.sha256) > /dev/null
t=$(mktemp -d)
rustc --edition=2021 -O -C overflow-checks=yes audit.rs -o "$t/audit"
for p in 65521 65537; do
 "$t/audit" "$p" "$g" "$w/clifford/basis.bin" "$w/mixed/results/final-$p.log" >> "$t/audit.log"
done
if test -e audit.log; then cmp "$t/audit.log" audit.log; else cp "$t/audit.log" audit.log; fi
cat audit.log
