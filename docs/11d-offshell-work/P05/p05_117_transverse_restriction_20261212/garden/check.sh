#!/bin/sh
set -eu
cd "$(dirname "$0")"
(cd .. && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256 && shasum -a 256 -c INPUTS.sha256)
t=$(mktemp -d)
rustc -O --edition=2021 signed.rs -o "$t/signed"
"$t/signed" > "$t/masks" 2> "$t/log"
cmp masks.tsv "$t/masks"
cmp signed.log "$t/log"
rustc -O --edition=2021 independent.rs -o "$t/independent"
"$t/independent" > "$t/audit"
cmp independent.log "$t/audit"
cat "$t/log" "$t/audit"
