#!/bin/sh
set -eu
cd "$(dirname "$0")"
for x in top pure coupled; do
 rustc -Awarnings -O -C overflow-checks=yes --edition=2021 "$x"_recompute.rs -o "$x"_recompute
 ./"$x"_recompute > "$x"_control.tmp
 cmp "$x"_control.tmp "$x"_recompute.log
done
cmp pure_recompute.log five_mix2_cert.log
cmp coupled_recompute.log certificate.log
grep '^Tprime mask 00011\|^Tprime mask 00101\|^Tprime mask 00110' five_jet.log > top_control_expected.tmp
cmp top_control_expected.tmp top_recompute.log
shasum -a 256 -c COPIED.sha256
shasum -a 256 -c SEAL.sha256
