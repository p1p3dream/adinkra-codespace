#!/bin/sh
set -eu
cd "$(dirname "$0")"
for h in plane orbit-cut point-cut mixed saturation; do shasum -a 256 -c "$h.sha256"; done
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
for t in plane plane_invariant orbit_cut; do
 rustc --edition=2021 -O -C overflow-checks=on "$t.rs" -o "$w/test"
 "$w/test" > "$w/out"
 cmp "$w/out" "$t.log"
 cat "$w/out"
done
