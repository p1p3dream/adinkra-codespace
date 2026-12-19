#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
(cd ../spin8 && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) > /dev/null
(cd "$w" && shasum -a 256 -c PACKAGE.sha256) > /dev/null
t=$(mktemp -d)
rustc --edition=2021 -O -C overflow-checks=yes roots.rs -o "$t/roots"
for p in 65521 65537; do
 gzip -dc "$w/mixed/results/decision-$p.tsv.gz" > "$t/rows"
 "$t/roots" "$p" "$w/clifford/basis.bin" "$g" < "$t/rows" >> "$t/roots.log"
done
if test -e roots.log; then cmp "$t/roots.log" roots.log; else cp "$t/roots.log" roots.log; fi
cat roots.log
