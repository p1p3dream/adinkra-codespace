#!/usr/bin/env bash
set -euo pipefail
map="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
while [[ ! -s compiled_utc ]]; do
  if ! kill -0 "$(cat build.pid)" 2>/dev/null; then tail -45 build-linked.log; exit 2; fi
  sleep 3
done
export LC_ALL=C ADYNKRA_P3_CANARY_MAX_WORDS=2 ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1
run() {
  local name="$1" mode="$2" rc=0
  mkdir "$name"
  cp -a snapshot/. "$name/"
  date -u +%FT%TZ
  ADYNKRA_P3_FAST_RAW_ACCOUNTING="$mode" ./target/release/adinkra-codespace \
    adynkra-11d-second-momentum-p3-gpu-three-prime-worker 21 "$map" "$name" 0 21474836480 \
    >"$name/outer.log" 2>&1 || rc=$?
  if ! grep -q "intentional p3 three-prime stop after durable checkpoint" "$name/outer.log"; then
    tail -45 "$name/outer.log"; echo "unexpected return $rc"; return 2
  fi
  jq -c '{next_word_ordinal,next_batch_ordinal}' "$name/jobs/p3-g21-mp012/checkpoint.json"
}
run base1 0
run fast1 1
python3 compare_p3_fast_raw_accounting.py . base1 fast1 --group 21 > paired-first.json.tmp
mv paired-first.json.tmp paired-first.json
run fast2 1
run base2 0
python3 compare_p3_fast_raw_accounting.py . base1 fast1 fast2 base2 --group 21 > paired-repeats.json.tmp
mv paired-repeats.json.tmp paired-repeats.json
date -u +%FT%TZ > finished_utc
