#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p p0-weyl/production
for n in $(seq 0 76); do
   printf -v stub 'exact-source-column-%02d' "$n"
   until [[ -s "p0-full/$stub.json" ]]; do
     if [[ -e p0-full/finished_utc ]]; then echo "missing terminal column $n" >&2; exit 1; fi
     sleep 2
   done
   h=$(jq -r .rows_sha256 "p0-full/$stub.json")
   printf '%s  %s\n' "$h" "p0-full/$stub.bin" | sha256sum -c -
   [[ ! -e "p0-weyl/production/c$n.jsonl" ]]
   p0-weyl/weyl exact-export/tables.bin p0-full p0-weyl/route.txt weyl "$n" p0-weyl/production \
     >"p0-weyl/production/c$n.partial"
   mv "p0-weyl/production/c$n.partial" "p0-weyl/production/c$n.jsonl"
done
date -u +%FT%TZ >p0-weyl/production/finished_utc
