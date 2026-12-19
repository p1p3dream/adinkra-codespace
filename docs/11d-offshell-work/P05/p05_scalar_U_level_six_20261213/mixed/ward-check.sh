#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a256 -c inputs.sha256 decision.sha256 audit.sha256 ward.sha256 ward-audit.sha256
d=$(mktemp -d)
trap 'rm -f "$d/test" "$d/out"; rmdir "$d"' EXIT
for f in invariants shear_audit direct exceptional leading shortlist charcut;do
 rustc --edition=2021 -C overflow-checks=yes -O "$f.rs" -o "$d/test"
 "$d/test" > "$d/out"
 cmp "$d/out" "$f.log"
 echo "$f verified"
done
