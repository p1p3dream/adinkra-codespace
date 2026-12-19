#!/bin/sh
set -eu
cd "$(dirname "$0")"
(cd ../spin7 && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
g=../../../../../../results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
t=$(mktemp -d)
for f in bounds mask; do
 rustc --edition=2021 -C overflow-checks=yes -O "$f.rs" -o "$t/$f"
 "$t/$f" "$g" > "$t/$f.log"
 if test -e "$f.log"; then cmp "$t/$f.log" "$f.log"; else cp "$t/$f.log" "$f.log"; fi
 cat "$f.log"
done
