#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$HOME/adynkra-runs
maps=$base/second-momentum-full-maps-composite-20260824
old=$base/physical-x5-highest.TSn8VJ/production-leading
bin=target/release/adinkra-codespace
expected=$(awk 'NR==1{print $1}' inputs.sha256)
[[ $(sha256sum "$bin" | awk '{print $1}') = "$expected" ]]
shopt -s nullglob
while true; do
  ready=(ahead-g24/leading-g24-w*.json)
  if (( ${#ready[@]} == 1 )); then
    jq -e '.resident_leading_hook and .word_start==0 and .word_end_exclusive==.word_count_total and .ordinals==[35,36,37]' "${ready[0]}"
    break
  fi
  pid=$(cat ahead-g24.pid)
  if ! ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; then exit 5; fi
  sleep 3
done
export LC_ALL=C ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1
for g in 25 26 27 28 29 30 31; do
  if compgen -G "$old/leading-g$g-w*.json" >/dev/null; then continue; fi
  while [ "$(nvidia-smi -i 0 --query-gpu=memory.free --format=csv,noheader,nounits)" -lt 8500 ]; do sleep 5; done
  date -u +%FT%TZ > "ahead-g$g.started_utc"
  nice -n 14 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream "$g" "$maps" "ahead-g$g" all 0 10737418240 >"ahead-g$g.log" 2>&1
  jq -e '.resident_leading_hook and .word_start==0 and .word_end_exclusive==.word_count_total and .next_word==.word_count_total' ahead-g"$g"/leading-g"$g"-w*.json
  date -u +%FT%TZ > "ahead-g$g.finished_utc"
done
date -u +%FT%TZ > ahead.finished_utc
