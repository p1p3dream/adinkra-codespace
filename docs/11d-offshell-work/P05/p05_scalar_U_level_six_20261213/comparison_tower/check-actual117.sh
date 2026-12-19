#!/bin/sh
# Verify receipts only; no solvers, archived programs or physical probes.
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c actual117.sha256
sh check-117-audit.sh
for m in global731 whole19 neutral-wall null-translations null-volume; do
    shasum -a 256 -c "$m.sha256"
done
sh check-ray19.sh
a=../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.tar.gz
checkmember() {
    digest=$(tar -xOzf "$a" "$1" | shasum -a 256 | awk '{print $1}')
    test "$digest" = "$2"
    printf '%s: %s\n' "$1" "$digest"
}
checkmember 117-explicit-copy.json 536678635608d77762935a21dca7247a47f5bf1c54869dc598e9b7d5291ae3b0
checkmember lattice/literal117.json e674265d1cedbcaeb510217d1a8b17d82651e6236a16976d63f27afec8d95071
(cd ../../p05_117_vertex_exact_thresholds_20261209
 shasum -a 256 -c SHA256SUMS
 shasum -a 256 -c PARENTS.sha256)
(cd ../../p05_117_origin_basechange_20261209
 for m in SHA256SUMS TOR-SHA256SUMS DEFECT-TOR-SHA256SUMS; do shasum -a 256 -c "$m"; done)
(cd ../../p05_117_origin_ordinary_comparator_20261209 && shasum -a 256 -c SHA256SUMS)
(cd ../../p05_117_kinetic_test_20261209 && shasum -a 256 -c PACKAGE.sha256)
grep -Fx 'minimum 117 invisible 66781' ten_invisible117.log
grep -Fx '117 jump at least 41184+1782=42966' ten_jump.log
grep -Fx 'rank 47913697280; units 731105; retained rank 22053988007936' ten_global731_sum.log
grep -Fx "13 distinct, min first 8 > 4; 11*731105 - 1913626 = 6128529" ten_117_units.log
grep -Fx "minimum at character level 58672" ten_jump117_dual.log
grep -Fx "504 checked; 0 failures; dual 586663" ten_v117_independent.log
grep -Fx "invisible: 586663 with d=97524; both primal certificates checked" ten_117_primal.log
grep -Fx "Complete column match; minima incompatible." ten_117_join.log
printf '%s\n' 'Verified archived bindings and local receipt hashes, not a replay of physical ranks.'
