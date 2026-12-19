#!/bin/sh
set -eu
cd "$(dirname "$0")"
for h in null-repair spin-wedge higher depth saturation; do shasum -a 256 -c "$h.sha256"; done
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
rustc -O --edition=2021 -C overflow-checks=on low.rs -o "$w/test"
"$w/test" > "$w/out"
cmp "$w/out" low.log
cat "$w/out"
