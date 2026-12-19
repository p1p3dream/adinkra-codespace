#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
(cd ../.. && shasum -a 256 -c INPUTS.sha256) >/dev/null
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
(cd ../rigidity && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
(cd "$w" && shasum -a 256 -c PACKAGE.sha256) >/dev/null
t=$(mktemp -d)
trap 'rm -f "$t/project.rs" "$t/project" "$t/project.log" "$t/audit" "$t/audit.log" "$t/65521" "$t/65537"; rmdir "$t"' EXIT
for p in 65521 65537; do gzip -dc "$w/mixed/results/joined-$p.tsv.gz" > "$t/$p"; done
# Add a continuation to the pinned signed-axis constructor, exposing its C8 matrix.
sed '$d' ../rigidity/action.rs > "$t/project.rs"
echo 'project(&c8,&even);}' >> "$t/project.rs"
cat project.rs >> "$t/project.rs"
rustc --edition=2021 -C overflow-checks=yes -O "$t/project.rs" -o "$t/project"
"$t/project" "$g" "$w/clifford/basis.bin" "$t/65521" "$t/65537" > "$t/project.log"
cmp project.log "$t/project.log"
cat "$t/project.log"
rustc --edition=2021 -C overflow-checks=yes -O audit.rs -o "$t/audit"
"$t/audit" "$g" "$w/clifford/basis.bin" "$t/65521" "$t/65537" > "$t/audit.log"
cmp audit.log "$t/audit.log"
cat "$t/audit.log"
