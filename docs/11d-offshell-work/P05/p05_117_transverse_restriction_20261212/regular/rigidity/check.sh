#!/bin/sh
set -eu
cd "$(dirname "$0")"
for i in gl4 quotient maximum spin8 spin7; do
  (cd "../$i" && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
done
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
echo "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b  $g" | shasum -a 256 -c -
t=$(mktemp -d)
trap 'rm -f "$t/action" "$t/action.log" "$t/jets" "$t/jets.log"; rmdir "$t"' EXIT
for f in action jets; do
  rustc --edition=2021 -O -C overflow-checks=yes "$f.rs" -o "$t/$f"
  "$t/$f" "$g" > "$t/$f.log"
  cmp "$t/$f.log" "$f.log"
  cat "$t/$f.log"
done
