#!/bin/sh
set -eu
cd "$(dirname "$0")"; mkdir spectral.claim; trap 'rmdir spectral.claim' EXIT
P=$1; G=$2; K=$3; S=$4; U=/private/tmp/p05-full-sixth-universal
while [ ! -s "$K/final-k6-spectral-audit.json" ];do sleep 20;done
mkdir spectral; target/release/p05-sixth-full-repair spectral spectral "$U" "$K" "$S"
target/release/verify spectral "$G" "$U/universal-even.tsv" >spectral/audit.tmp
jq -e '.accepted and (.fixture==false)' spectral/audit.tmp >/dev/null; mv spectral/audit.tmp spectral/audit.json
mkdir "$P/spectral"; cp spectral/decision.json spectral/audit.json "$K/final-k6-spectral-audit.json" "$S/final-scalar-harmonic-audit.json" "$P/spectral/"
for k in even upper; do gzip -nc "spectral/quadratic-gram-$k.tsv" >"$P/spectral/quadratic-gram-$k.tsv.gz"; done
(cd "$P/spectral";shasum -a 256 *.gz *.json >SHA256SUMS;shasum -a 256 -c SHA256SUMS)
cat spectral/decision.json spectral/audit.json
