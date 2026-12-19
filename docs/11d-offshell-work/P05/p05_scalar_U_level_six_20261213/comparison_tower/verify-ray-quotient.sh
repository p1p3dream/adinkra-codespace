#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c ray-quotient.sha256
shasum -a 256 -c decision.sha256
(cd ../gauge_rigidity && for h in lift audit decision inputs; do shasum -a 256 -c "$h.sha256"; done)
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
rustc --edition=2021 -O -C overflow-checks=on ray_quotient.rs -o "$w/test"
"$w/test" > "$w/out"
cmp "$w/out" ray_quotient.log
cat "$w/out"
