#!/bin/sh
set -eu
cd "$(dirname "$0")"
for h in mirror pure old decision; do shasum -a 256 -c "$h.sha256"; done
w=$(mktemp -d)
trap 'rm -f "$w/test" "$w/out"; rmdir "$w"' EXIT
for t in descent branches mirror; do
    rustc -O --edition=2021 -C overflow-checks=on "$t.rs" -o "$w/test"
    "$w/test" > "$w/out"
    cmp "$w/out" "$t.log"
    cat "$w/out"
done
