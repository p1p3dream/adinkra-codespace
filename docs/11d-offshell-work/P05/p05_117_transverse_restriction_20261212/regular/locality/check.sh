#!/bin/sh
set -eu
cd "$(dirname "$0")"
b=../../../p05_117_origin_basechange_20261209
a=../../../p05_117_origin_ordinary_comparator_20261209
(cd "$b"; shasum -a 256 -c TOR-SHA256SUMS >/dev/null)
(cd "$a"; shasum -a 256 -c SHA256SUMS >/dev/null)
t=$(mktemp -d)
trap 'rm -f "$t/run" "$t/out"; rmdir "$t"' EXIT
for m in window independent; do
 rustc -O --edition 2021 -C overflow-checks=yes "$m.rs" -o "$t/run"
 "$t/run" "$b/tor-bwb.tsv" "$a/origin.json" > "$t/out"
 diff -u "$m.log" "$t/out"
done
