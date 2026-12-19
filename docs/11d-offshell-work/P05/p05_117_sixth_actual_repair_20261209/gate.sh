#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir gate.claim || exit 3
trap 'rmdir gate.claim' EXIT
K=$(cat /private/tmp/p05-sixth-k-prod.current)
S=$(cat /private/tmp/p05-sixth-scalar.current)
U=/private/tmp/p05-full-sixth-universal
P=$1
G=$2
while :; do
 if test -s "$K/final-b6-audit.json" && test -s "$S/final-scalar-audit.json"; then
  mkdir actual
  target/release/p05-sixth-full-repair physical actual "$U" "$K" "$S"
  target/release/verify actual "$G" "$U/universal-even.tsv" >actual/audit.tmp
  jq -e '.accepted and (.fixture==false)' actual/audit.tmp >/dev/null
  mv actual/audit.tmp actual/audit.json
  mkdir "$P/actual"; cp actual/decision.json actual/audit.json "$K/final-b6.json" "$K/final-b6-audit.json" "$S/final-scalar.json" "$S/final-scalar-audit.json" "$P/actual/"
  gzip -nc actual/quadratic-gram-even.tsv >"$P/actual/quadratic-gram-even.tsv.gz"
  gzip -nc actual/quadratic-gram-upper.tsv >"$P/actual/quadratic-gram-upper.tsv.gz"
  (cd "$P/actual"; shasum -a 256 *.json *.gz >SHA256SUMS; shasum -a 256 -c SHA256SUMS)
  cat actual/decision.json actual/audit.json; exit 0
 fi
 printf '%s K:%s scalar:%s\n' "$(date -u +%FT%TZ)" "$(tail -1 "$K/coverage.tsv")" "$(tail -1 "$S/collector.log")" >>status.log
 sleep 60
done
