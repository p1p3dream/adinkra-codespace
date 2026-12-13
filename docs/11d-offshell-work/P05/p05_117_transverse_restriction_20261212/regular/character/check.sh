#!/bin/sh
set -eu
cd "$(dirname "$0")"
scratch=$(mktemp -d)
trap 'rm -f "$scratch/check" "$scratch/out"; rmdir "$scratch"' EXIT
rustc --edition 2021 -O -C overflow-checks=yes count.rs -o "$scratch/check"
"$scratch/check" > "$scratch/out"
diff -u count.log "$scratch/out"
