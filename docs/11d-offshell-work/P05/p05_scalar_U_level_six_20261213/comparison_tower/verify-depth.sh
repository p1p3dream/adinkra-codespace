#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c depth.sha256
shasum -a 256 -c saturation.sha256 >/dev/null
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
rustc -O --edition=2021 -C overflow-checks=on depth.rs -o "$w/test"
"$w/test" > "$w/out"
cmp "$w/out" depth.log
cat "$w/out"
