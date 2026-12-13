#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c INPUTS.sha256
tmp=$(mktemp -d)
f=../p05_full32_standalone_117_irreducible_wave_carrier-20261205.tar.gz
tar xOf "$f" 117-explicit-copy.json > "$tmp/z"
tar xOf "$f" lattice/literal117.json > "$tmp/lift"
test "$(shasum -a 256 "$tmp/z" | cut -d' ' -f1)" = 536678635608d77762935a21dca7247a47f5bf1c54869dc598e9b7d5291ae3b0
test "$(shasum -a 256 "$tmp/lift" | cut -d' ' -f1)" = e674265d1cedbcaeb510217d1a8b17d82651e6236a16976d63f27afec8d95071
jq -e '.rank_single117 == 14 and .augmented_single117 == 14 and (.single117|length)==128' "$tmp/z" >/dev/null
jq -e '.delta_z.raw_rows_solved_count1==34 and .delta_z.count1_corrected_support==0 and .z_minus_w.raw_rows_solved_count1_and_count3==1138 and .z_minus_w.count1_corrected_support==0 and .z_minus_w.count3_corrected_support==0' "$tmp/lift" >/dev/null
for t in decision audit; do
 rustc -O --edition=2021 -C overflow-checks=yes "$t.rs" -o "$tmp/$t"
 "$tmp/$t" > "$tmp/$t.log"
 cmp "$tmp/$t.log" "$t.log"
 cat "$tmp/$t.log"
done
