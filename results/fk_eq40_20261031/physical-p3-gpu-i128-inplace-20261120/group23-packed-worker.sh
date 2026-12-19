#!/usr/bin/env bash
# This script is restricted to the isolated build directory and archived input.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-i128-worker.* ]]
[[ $(jq -c '.columns' snapshot/snapshot-receipt.json) == '[32,33,34]' ]]
sha256sum -c binary.sha256
export LC_ALL=C ADYNKRA_P3_CANARY_MAX_WORDS=2 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
export ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1
map="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
run() {
  local name="$1" pack="$2" rc=0
  mkdir "$name"
  cp -a snapshot/. "$name/"
  printf '%s %s pack=%s\n' "$(date -u +%FT%TZ)" "$name" "$pack"
  ADYNKRA_P3_GPU_I128_PACK="$pack" target/release/adinkra-codespace \
    adynkra-11d-second-momentum-p3-gpu-three-prime-worker 23 "$map" "$name" 0 21474836480 \
    >"$name/outer.log" 2>&1 || rc=$?
  if ! grep -q 'intentional p3 three-prime stop after durable checkpoint' "$name/outer.log"; then
    tail -40 "$name/outer.log"; echo "unexpected return $rc"; return 2
  fi
}
run base1 0
run fast1 1
python3 compare_p3_fast_raw_accounting.py . base1 fast1 --group 23 --variant i128-pack > first.json.tmp
mv first.json.tmp first.json
run fast2 1
run base2 0
python3 compare_p3_fast_raw_accounting.py . base1 fast1 fast2 base2 --group 23 --variant i128-pack > paired.json.tmp
mv paired.json.tmp paired.json
date -u +%FT%TZ > finished_utc
