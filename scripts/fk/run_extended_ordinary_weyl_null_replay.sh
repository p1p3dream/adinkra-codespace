#!/usr/bin/env bash
set -euo pipefail
cd "${1:?isolated worker root}"
d=p0-weyl/prime-extension
mkdir -p "$d"
while [[ ! -s p0-weyl/dependency-queue/finished_utc ]]; do sleep 10; done
r=p0-weyl/dependency-queue/rank-n77.json
python3 p0-weyl/extend_ordinary_weyl_null_prime_replay.py prepare "$r" p0-weyl/production \
  p0-weyl/dependency-queue "$d" "$d/pivot-inputs.json"
for j in $(jq -r '.vectors[].free_column' "$d/pivot-inputs.json"); do
  python3 p0-weyl/replay_ordinary_null_weyl_dependencies.py "$d/pivot-inputs.json" p0-full ordinary-p0-schedule.json \
   p0-weyl/route.txt exact-export/tables.bin p0-weyl/combo-replay/combo "$d/c$j" "$j"
done
python3 p0-weyl/extend_ordinary_weyl_null_prime_replay.py solve "$r" p0-weyl/production \
  p0-weyl/dependency-queue "$d" "$d/extended-kernel-candidates.json"
date -u +%FT%TZ >"$d/finished_utc"
