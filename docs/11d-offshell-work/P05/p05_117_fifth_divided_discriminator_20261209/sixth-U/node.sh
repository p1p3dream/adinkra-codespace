#!/bin/sh
set -eu
cd "$(dirname "$0")"; id=$1
awk -v k="$id" '$1==k{ok=1}END{exit !ok}' reduced8.tsv
[ ! -f "nodes/$id.json" ] || exit 0
mkdir "claims/$id"
./runner.sh "$id" >"nodes/.$id.part" 2>"logs/$id.log"
jq -e --argjson i "$id" '.axis==$i and (.right_splits|length)==7 and (.right_splits|all(length==5))' "nodes/.$id.part" >/dev/null
ln "nodes/.$id.part" "nodes/$id.json"
