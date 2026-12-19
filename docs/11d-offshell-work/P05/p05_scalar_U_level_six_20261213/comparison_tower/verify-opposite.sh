#!/bin/sh
set -eu
cd "$(dirname "$0")"
for h in opposite margins neutral pure decision; do shasum -a 256 -c "$h.sha256"; done
(cd ../../p05_117_transverse_restriction_20261212/regular/strict_parent && shasum -a 256 -c decision.sha256)
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
for t in opposite slice; do
    rustc -O --edition=2021 -C overflow-checks=on "$t.rs" -o "$w/test"
    "$w/test" > "$w/out"
    cmp "$w/out" "$t.log"
    cat "$w/out"
done
