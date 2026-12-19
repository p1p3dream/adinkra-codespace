#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c decision.sha256
shasum -a 256 -c audit.sha256
out=$(mktemp -d)
trap 'rm -f "$out"/vertex "$out"/census "$out"/check "$out"/result; rmdir "$out"' EXIT
for name in vertex census check; do
    rustc --edition 2021 -O -C overflow-checks=yes "$name.rs" -o "$out/$name"
    "$out/$name" > "$out/result"
    diff -u "$name.log" "$out/result"
    cat "$out/result"
done
