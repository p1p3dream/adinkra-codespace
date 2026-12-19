#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
test "$(shasum -a 256 "$g"|cut -d' ' -f1)" = 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b
test "$(shasum -a 256 "$w/PACKAGE.sha256"|cut -d' ' -f1)" = 4a06d94d23e3dad111e78a864353e5fe1df69700899e3f2b4efcc346d899d9e5
(cd "$w" && shasum -a 256 -c PACKAGE.sha256 >/dev/null)
(cd ../low && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
t=$(mktemp -d)
for k in test audit; do rustc --edition=2021 -O -C overflow-checks=yes "$k.rs" -o "$t/$k"; done
for p in 65521 65537; do
 gzip -dc "$w/mixed/results/decision-$p.tsv.gz" > "$t/rows"
 "$t/test" "$p" "$w/clifford/basis.bin" "$g" < "$t/rows" >> "$t/test.log"
 "$t/audit" "$p" "$g" "$w/clifford/basis.bin" "$w/mixed/results/final-$p.log" >> "$t/audit.log"
done
for k in test audit; do cmp "$t/$k.log" "$k.log"; done
