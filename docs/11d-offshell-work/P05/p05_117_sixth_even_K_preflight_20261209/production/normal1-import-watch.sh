#!/bin/sh
set -eu
cd "$(dirname "$0")"
R=$(cat remote.path)
H=7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48
mkdir normal1-import.claim || exit 3
trap 'rmdir normal1-import.claim' EXIT
mkdir -p normal1-inbox
while :; do
 rsync -a --ignore-existing --include='*/' --include='n1-*.json' --include='plan-*.json' --include='priority-normal1-finish.json' --exclude='*' "stonkbot:$R/normal1-priority-nodes/" normal1-inbox/ || true
 count=0
 while read -r id rt; do
  src="normal1-inbox/$id/$rt"
  test -f "$src/priority-normal1-finish.json" || continue
  if [ ! -f "$src/admitted.json" ]; then
    ./target/release/admit_normal1 "$src" "$id" "$rt" "normal1-priority-plans/$id-$rt.json" "nodes/$id/$rt" >"$src/.admitted.$$"
    ln "$src/.admitted.$$" "$src/admitted.json"
  fi
  count=$((count+1))
 done <normal1-priority.tsv
 date '+%s' | tr '\n' ' ' >>normal1-coverage.tsv; echo "$count" >>normal1-coverage.tsv
 if [ "$count" = 12 ]; then
   find normal1-inbox -name admitted.json -print |sort |xargs shasum -a 256 > .normal1-manifest.$$
   ln .normal1-manifest.$$ normal1-priority-accepted.sha256
   break
 fi
 sleep 20
done
