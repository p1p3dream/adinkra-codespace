#!/bin/sh
set -eu
cd "$(dirname "$0")"
export SPARSE_ROSTER="$PWD/K-roster.tsv"
export SPARSE_ROSTER_SHA=7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48
WG=44cd00e8e1bc9749bd5c9e0a6291e520aeaa19626fc3fde4b1c8f69c6ad96080
test "$(shasum -a 256 K-roster.tsv | awk '{print $1}')" = "$SPARSE_ROSTER_SHA"
test "$(shasum -a 256 K-weights.tsv | awk '{print $1}')" = "$WG"
mkdir sparse-dispatcher.claim || exit 3
trap 'rmdir sparse-dispatcher.claim' EXIT
xargs -n 2 -P "${K_WORKERS:-8}" ./sparse-dispatch.sh <sparse-queue.tsv >sparse-dispatcher.log 2>&1 || true
# A first pass can see a still-running original shard. Collect missing shards once,
# do not rerun or interrupt any existing owner, and never bypass a persistent cap.
while read -r id rt; do
  if [ ! -e "nodes/$id/$rt/sparse-finish-$SPARSE_ROSTER_SHA.json" ] && [ ! -d "claims/$id-$rt" ]; then
    printf '%s %s\n' "$id" "$rt"
  fi
done < sparse-queue.tsv > sparse-missing.tsv
if [ -s sparse-missing.tsv ]; then xargs -n 2 -P "${K_WORKERS:-8}" ./sparse-dispatch.sh <sparse-missing.tsv > sparse-retry.log 2>&1 || true; fi
./target/release/join K-roster.tsv "$SPARSE_ROSTER_SHA" K-weights.tsv "$WG" > .join-final.$$.json
if jq -e '.complete' .join-final.$$.json >/dev/null; then
  ln .join-final.$$.json accepted-K-arithmetic.json
else
  ln .join-final.$$.json incomplete-K-arithmetic.json
fi
