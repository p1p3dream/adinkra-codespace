#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
(cd ../extension && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
(cd "$w" && shasum -a 256 -c PACKAGE.sha256) >/dev/null
t=$(mktemp -d)
trap 'rm -f "$t/65521" "$t/65537" "$t/fifth" "$t/audit" "$t/fifth.log" "$t/audit.log"; rmdir "$t"' EXIT
for p in 65521 65537; do gzip -dc "$w/mixed/results/joined-$p.tsv.gz" > "$t/$p"; done
for f in fifth audit; do
 rustc --edition=2021 -O -C overflow-checks=yes "$f.rs" -o "$t/$f"
 set -- "$w/clifford/basis.bin" "$t/65521" "$t/65537"
 if test "$f" = audit; then set -- ../extension/project.log "$@"; fi
 "$t/$f" "$@" > "$t/$f.log"
 cmp "$t/$f.log" "$f.log"
 cat "$f.log"
done
