#!/bin/sh
set -eu
cd "$(dirname "$0")"
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
test "$(shasum -a 256 "$g" | cut -d' ' -f1)" = 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b
(cd ../quotient && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
t=$(mktemp -d)
for i in line verify; do
 rustc --edition=2021 -O -C overflow-checks=yes "$i.rs" -o "$t/$i"
 "$t/$i" "$g" > "$t/$i.log"
 cmp "$t/$i.log" "$i.log"
done
