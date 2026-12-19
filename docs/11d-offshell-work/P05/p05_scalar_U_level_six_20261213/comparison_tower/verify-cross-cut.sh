#!/bin/sh
set -eu
cd "$(dirname "$0")"
for h in cross-cut opposite neutral; do shasum -a 256 -c "$h.sha256"; done
(cd ../../p05_117_transverse_restriction_20261212/regular/strict_parent && shasum -a 256 -c decision.sha256)
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
rustc --edition=2021 -O -C overflow-checks=on cross_cut.rs -o "$w/test"
"$w/test" > "$w/out"
cmp "$w/out" cross_cut.log
cat "$w/out"
