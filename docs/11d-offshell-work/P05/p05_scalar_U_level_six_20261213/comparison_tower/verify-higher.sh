#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c higher.sha256
shasum -a 256 -c depth.sha256 >/dev/null
shasum -a 256 -c saturation.sha256 >/dev/null
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
for s in high shear6; do
    rustc -O --edition=2021 -C overflow-checks=on "$s.rs" -o "$w/test"
    "$w/test" > "$w/out"
    cmp "$w/out" "$s.log"
    tail -1 "$w/out"
done
