#!/bin/sh
# One-way transition from finished character receipts. No scheduling or search.
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c pairprice-input.sha256
out=ten_pairprice.log
if test -e "$out"; then
    test -f pairprice-output.sha256 || { echo "Unsealed output: inspect, do not repeat" >&2; exit 1; }
    shasum -a 256 -c pairprice-output.sha256
    echo 'Already handed off; no execution.'
    exit 0
fi
test ! -e pairprice-output.sha256
# Reserve once; a failed transition needs inspection, not an automatic retry.
set -C
: >pairprice-started.txt
work=$(mktemp -d)
printf 'Reader work area %s\n' "$work" >>pairprice-started.txt
rustc --edition 2021 -C overflow-checks=on -O ten_pairprice.rs -o "$work/read"
"$work/read" >"$work/output"
shasum -a 256 -c pairprice-input.sha256
cat "$work/output" >"$out"
shasum -a 256 pairprice-input.sha256 "$out" >pairprice-output.sha256
cat "$out"
