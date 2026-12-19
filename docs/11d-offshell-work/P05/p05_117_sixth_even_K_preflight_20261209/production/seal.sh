#!/bin/sh
set -eu
cd "$(dirname "$0")"
H=7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48
W=44cd00e8e1bc9749bd5c9e0a6291e520aeaa19626fc3fde4b1c8f69c6ad96080
R=$(cat remote.path)
[ ! -e final-b6.json ] || exit 0
mkdir seal.claim || exit 3
trap 'rmdir seal.claim' EXIT
date +%s >seal-started.epoch
while :; do
 # All remote JSONs are finalized by no-replace links; ignore hidden temps.
 rsync -a --ignore-existing --exclude='.*' "stonkbot:$R/nodes/" nodes/ || true
 done_count=$(find nodes -type f -name "sparse-finish-$H.json" | wc -l | tr -d ' ')
 live_local=$(find claims -mindepth 1 -maxdepth 1 -type d | wc -l | tr -d ' ')
 live_remote=$(ssh -o BatchMode=yes stonkbot "cd '$R' && find claims -mindepth 1 -maxdepth 1 -type d | wc -l" || printf uncertain)
 printf '%s\t%s\t%s\t%s\n' "$(date +%s)" "$done_count" "$live_local" "$live_remote" >>coverage.tsv
 if [ "$done_count" = 935 ]; then
   ./target/release/join K-roster.tsv "$H" K-weights.tsv "$W" > .fraction.$$.json
   jq -e '.complete and .b6' .fraction.$$.json >/dev/null
   ./target/release/audit .fraction.$$.json "$H" "$W" .b6-receipts.$$.tsv .b6-result.$$.json .b6-audit.$$.json
   ln .b6-receipts.$$.tsv b6-receipts.tsv
   # Final report names the temporary path's exact bytes, which remain retained and immutable.
   ln .b6-result.$$.json final-b6.json
   ln .b6-audit.$$.json final-b6-audit.json
   shasum -a 256 b6-receipts.tsv final-b6.json final-b6-audit.json >final.sha256
   break
 fi
 if [ "$live_local" = 0 ] && [ "$live_remote" = 0 ] && [ ! -d sparse-dispatcher.claim ] && ssh -o BatchMode=yes stonkbot "cd '$R' && [ -f remote-finished.json ]"; then
    ./target/release/join K-roster.tsv "$H" K-weights.tsv "$W" >.blocked.$$.json
    ln .blocked.$$.json b6-final-blocker.json
    break
 fi
 sleep 30
done
