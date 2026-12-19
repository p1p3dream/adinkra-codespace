#!/bin/sh
set -eu
cd "$(dirname "$0")"
for x in ambient spin7 extension; do
 (cd "../$x" && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
done
t=$(mktemp -d)
trap 'rm -f "$t/bounds" "$t/audit" "$t/bounds.log" "$t/audit.log"; rmdir "$t"' EXIT
for f in bounds audit; do
 rustc --edition=2021 -O -C overflow-checks=yes "$f.rs" -o "$t/$f"
 "$t/$f" > "$t/$f.log"
 cmp "$t/$f.log" "$f.log"
 cat "$t/$f.log"
done
