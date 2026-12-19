#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
test "$(shasum -a 256 "$w/PACKAGE.sha256"|cut -d' ' -f1)" = 4a06d94d23e3dad111e78a864353e5fe1df69700899e3f2b4efcc346d899d9e5
(cd "$w" && shasum -a 256 -c PACKAGE.sha256 >/dev/null)
(cd ../.. && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256 && shasum -a 256 -c INPUTS.sha256) >/dev/null
t=$(mktemp -d)
for k in screen low verify; do rustc --edition=2021 -O -C overflow-checks=yes "$k.rs" -o "$t/$k"; done
for p in 65521 65537; do
 gzip -dc "$w/mixed/results/decision-$p.tsv.gz" > "$t/rows"
 test "$(wc -l < "$t/rows")" -eq 131
 "$t/low" "$p" < "$t/rows" >> "$t/screen.log"
 "$t/screen" "$p" "$w/clifford/basis.bin" < "$t/rows" > "$t/s$p"
 "$t/verify" "$p" "$w" < "$t/rows" > "$t/v$p"
 grep '^hits ' "$t/s$p" > "$t/masks$p"
 grep '^hits ' "$t/v$p" > "$t/a$p"
 cmp "$t/a$p" "$t/masks$p"
 grep -v '^hits ' "$t/s$p" >> "$t/screen.log"
 grep -v '^hits ' "$t/v$p" >> "$t/verify.log"
done
cmp "$t/masks65521" "$t/masks65537"
for k in screen.log verify.log masks65521; do
 if test -e "$k"; then cmp "$t/$k" "$k"; else cp "$t/$k" "$k"; fi
done
cat verify.log
