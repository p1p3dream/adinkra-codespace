#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c neutral.sha256
(cd ../old_minimal && shasum -a 256 -c vertex.sha256)
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
for t in neutral neutral4; do
    rustc -O --edition=2021 -C overflow-checks=on "$t.rs" -o "$w/test"
    "$w/test" > "$w/out"
    cmp "$w/out" "$t.log"
    cat "$w/out"
done
