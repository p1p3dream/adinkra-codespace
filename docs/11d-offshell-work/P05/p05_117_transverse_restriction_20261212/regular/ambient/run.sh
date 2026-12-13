#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
(cd "$w" && shasum -a 256 -c PACKAGE.sha256) >/dev/null
(cd ../rigidity && shasum -a 256 -c decision.sha256) >/dev/null
t=$(mktemp -d)
trap 'rm -f "$t/table" "$t/model" "$t/model.log"; rmdir "$t"' EXIT
for p in 65521 65537; do
 cfg=primary
 if test "$p" = 65537; then cfg=alt; fi
 gzip -dc "$w/mixed/results/decision-$p.tsv.gz" > "$t/table"
 rustc --edition=2021 --cfg "$cfg" -O -C overflow-checks=yes model.rs -o "$t/model"
 "$t/model" "$w/clifford/basis.bin" "$t/table" "$g" "$w/mixed/results/contract-channels.json" > "$t/model.log"
 cmp "model-$p.log" "$t/model.log"
 head -6 "$t/model.log"
 cfg=primary
 if test "$p" = 65521; then cfg=small; fi
 rustc --edition=2021 --cfg "$cfg" -O -C overflow-checks=yes independent.rs -o "$t/model"
 "$t/model" "$g" "$w/clifford/basis.bin" < "$t/table" > "$t/model.log"
 cmp "independent-$p.log" "$t/model.log"
 tail -4 "$t/model.log"
done
