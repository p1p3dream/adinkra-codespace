#!/bin/sh
set -eu
cd "$(dirname "$0")"
for h in envelope mirror pure old decision; do shasum -a 256 -c "$h.sha256"; done
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
rustc -O --edition=2021 -C overflow-checks=on envelope.rs -o "$w/test"
"$w/test" > "$w/out"
cmp "$w/out" envelope.log
cat "$w/out"
