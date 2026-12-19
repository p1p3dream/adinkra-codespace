#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c saturation.sha256
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
for s in saturation saturation_audit; do
    rustc -O --edition=2021 -C overflow-checks=on "$s.rs" -o "$w/test"
    "$w/test" > "$w/out"
    cmp "$w/out" "$s.log"
    tail -2 "$w/out"
done
