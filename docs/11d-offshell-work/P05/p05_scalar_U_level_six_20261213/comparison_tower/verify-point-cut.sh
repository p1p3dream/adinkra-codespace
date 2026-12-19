#!/bin/sh
set -eu
cd "$(dirname "$0")"
for h in point-cut mixed opposite; do shasum -a 256 -c "$h.sha256"; done
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
for t in point_audit point_graph; do
rustc --edition=2021 -O -C overflow-checks=on "$t.rs" -o "$w/test"
"$w/test" > "$w/out"
cmp "$w/out" "$t.log"
cat "$w/out"
done
