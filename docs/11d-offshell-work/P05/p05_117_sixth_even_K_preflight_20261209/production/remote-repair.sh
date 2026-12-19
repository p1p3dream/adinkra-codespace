#!/bin/sh
set -eu
cd "$(dirname "$0")"
export SPARSE_ROSTER="$PWD/K-roster.tsv"
export SPARSE_ROSTER_SHA=7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48
export K_PACK="$PWD/pack.bin" K_DET="$PWD/det.json" K_SEED="$PWD/seed.json.gz" K_ENGINE=rolling
[ "$(sha256sum remote-queue.tsv | awk '{print $1}')" = 72bace7bcc40b91724b95ba9ce1943665dba7e1bea7c4384617c2f23b0d4376f ]
mkdir claims/repair-active || exit 3
trap 'rmdir claims/repair-active' EXIT
while [ -d remote-dispatcher.claim ]; do sleep 20; done
while read -r id rt; do
 if [ ! -f "nodes/$id/$rt/sparse-finish-$SPARSE_ROSTER_SHA.json" ]; then printf '%s %s\n' "$id" "$rt"; fi
done <remote-queue.tsv >remote-repair.tsv
if [ -s remote-repair.tsv ]; then
 nice -n 5 xargs -n 2 -P 6 ./sparse-dispatch.sh <remote-repair.tsv >repair.log 2>&1 || true
fi
