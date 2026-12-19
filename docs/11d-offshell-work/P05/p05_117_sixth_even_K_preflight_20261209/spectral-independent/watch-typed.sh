#!/bin/sh
set -eu
cd "$(dirname "$0")"
root=/private/tmp/p05-sixth-k-prod.IdwWQ8vO
mkdir watch.claim
jq -r '.by_id[] | .[0] as $id | .[2][] | [$id,.[3],.[0],.[1],.[2],.[4],.[5],.[6]]|@tsv' priority-typed.json | awk -v root="$root" '{printf("%s/nodes/%s/%s/n%s-k%s-h%s-r%s-i%s-j%s.json\n",root,$1,$2,$3,$4,$5,$6,$7,$8)}' >watch.claim/expected.lst
while :; do
 M=$(while IFS= read -r p; do if [ ! -s "$p" ]; then printf 'x\n'; fi; done <watch.claim/expected.lst | wc -l|tr -d ' ')
 printf '%s outstanding typed receipts %s\n' "$(date -u +%FT%TZ)" "$M"
 if [ "$M" -eq 0 ]; then break; fi
 sleep 30
done
./target/release/factored "$root" >watch.claim/decision.tmp
jq -e '.complete==true' watch.claim/decision.tmp >/dev/null
./target/release/replay watch.claim/decision.tmp "$root" >watch.claim/audit.tmp
jq -e '.audit_complete and .paired_full_receipt' watch.claim/audit.tmp >/dev/null
ln watch.claim/decision.tmp final-k6-spectral.json
ln watch.claim/audit.tmp final-k6-spectral-audit.json
shasum -a 256 final-k6-spectral.json final-k6-spectral-audit.json
jq 'del(.rows)' final-k6-spectral.json
