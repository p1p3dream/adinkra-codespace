#!/bin/sh
set -eu
cd "$(dirname "$0")"
root=/private/tmp/p05-sixth-k-prod.IdwWQ8vO
old=/Users/brandon/code/adinkra-codespace/docs/11d-offshell-work/P05/p05_117_fifth_even_K_companion_20261209/independent/decision.json
mkdir watch-bridge.claim
jq -r '.by_id[] | .[0] as $id | .[2][] | [$id,.[3],.[0],.[1],.[2],.[4],.[5],.[6]]|@tsv' lower-bridge.json | awk -v root="$root" '{printf("%s/nodes/%s/%s/n%s-k%s-h%s-r%s-i%s-j%s.json\n",root,$1,$2,$3,$4,$5,$6,$7,$8)}' >watch-bridge.claim/expected.lst
while :; do
 M=$(while IFS= read -r p; do if [ ! -s "$p" ]; then printf 'x\n'; fi; done <watch-bridge.claim/expected.lst | wc -l|tr -d ' ')
 printf '%s outstanding bridge receipts %s\n' "$(date -u +%FT%TZ)" "$M"
 if [ "$M" -eq 0 ]; then break; fi
 sleep 30
done
./target/release/factored "$root" >watch-bridge.claim/typed.json
./target/release/replay watch-bridge.claim/typed.json "$root" >watch-bridge.claim/audit.json
./target/release/lower_bridge watch-bridge.claim/typed.json "$old" priority-typed.json >watch-bridge.claim/bridge.json
jq -e '.complete_n1==true' watch-bridge.claim/bridge.json >/dev/null
ln watch-bridge.claim/bridge.json final-k6-normal1-bridged.json
shasum -a 256 watch-bridge.claim/{typed,audit}.json final-k6-normal1-bridged.json
