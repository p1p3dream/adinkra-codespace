#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c decision.sha256
shasum -a 256 -c audit.sha256
out=$(mktemp -d)
trap 'rm -f "$out/tool" "$out/result"; rmdir "$out"' EXIT
for n in dual fibre graded response; do
    rustc --edition 2021 -O -C overflow-checks=yes "$n.rs" -o "$out/tool"
    "$out/tool" >"$out/result"
    diff -u "$n.log" "$out/result"
    tail -n 3 "$out/result"
done
