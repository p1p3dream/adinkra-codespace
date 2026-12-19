#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c decision.sha256
shasum -a 256 -c audit.sha256
out=$(mktemp -d)
trap 'rm -f "$out"/bridge "$out"/audit "$out"/pole "$out"/result; rmdir "$out"' EXIT
for n in bridge audit pole; do
    rustc --edition 2021 -O -C overflow-checks=yes "$n.rs" -o "$out/$n"
    "$out/$n" >"$out/result"
    diff -u "$n.log" "$out/result"
    tail -n 4 "$out/result"
done
