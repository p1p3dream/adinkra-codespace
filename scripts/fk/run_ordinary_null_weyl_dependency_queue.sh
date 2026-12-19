#!/usr/bin/env bash
# Canonically follow authenticated finished prefix artifacts. Rank output
# remains a lower bound until every complementary vector has replayed.
set -euo pipefail
cd "${1:?isolated worker root}"
queue=p0-weyl/dependency-queue
mkdir -p "$queue"
set -o noclobber
prev=0
for ((;;)); do
  n=$(find p0-weyl/production -maxdepth 1 -name 'c*.jsonl' -type f | wc -l)
  if (( n>prev )); then
    report="$queue/rank-n$n.json"
    candidates="$queue/candidates-n$n.json"
    python3 p0-weyl/audit_ordinary_null_weyl_rank.py p0-weyl/production p0-full ordinary-p0-schedule.json "$report"
    python3 p0-weyl/reconstruct_ordinary_null_weyl_kernel.py "$report" p0-weyl/production "$candidates"
    k=$(jq '.captured_columns|length' "$candidates")
    for free in $(jq -r '.vectors[].free_column' "$candidates"); do
      work="$queue/dep$free"
      [[ ! -d "$work" ]] || continue
      # Wait for the durable compressed column, not for archive-in-progress
      # files that can disappear after the reader has verified them.
      for j in $(jq -r --argjson c "$free" '.vectors[]|select(.free_column==$c)|.vector[][0]' "$candidates"); do
        if (( j>=5 )); then
          printf -v f 'p0-full/exact-source-column-%02d.bin.zst' "$j"
          while [[ ! -e "$f" ]]; do sleep 2; done
        fi
      done
      while [[ "$(nvidia-smi -i 0 --query-gpu=memory.free --format=csv,noheader,nounits)" -lt 9000 ]]; do sleep 3; done
      python3 p0-weyl/replay_ordinary_null_weyl_dependencies.py "$candidates" p0-full ordinary-p0-schedule.json \
        p0-weyl/route.txt exact-export/tables.bin p0-weyl/combo-replay/combo "$work" "$free"
    done
    prev=$k
  fi
  if (( prev==77 )) && [[ -s p0-weyl/production/finished_utc ]]; then
    date -u +%FT%TZ >"$queue/finished_utc"
    break
  fi
  sleep 4
done
