#!/bin/sh
# Read-only verification with respect to production. No native evaluator is called.
set -eu
e=$1
bin=$2
p05=$3
previous=$4
"$bin/held_join" "$e" "$previous/row10.json" "$previous/row11.json" "$previous/row12.json" > "$e/schur-verified.tmp"
j=$(shasum -a 256 "$e/schur-verified.tmp" | cut -d' ' -f1)
"$bin/minor" "$p05" "$e/schur-verified.tmp" "$j" b12ca6fd9e9388b34c9739e3febca50355346f7ce8d9ba113457d269d2d0dcf6 > "$e/minor.tmp"
mv "$e/schur-verified.tmp" "$e/schur-verified.json"
mv "$e/minor.tmp" "$e/minor.json"
cat "$e/minor.json"
