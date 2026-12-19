#!/usr/bin/env bash
# Run only against a private authenticated snapshot, never the live output root.
set -euo pipefail
[[ "$PWD" == /dev/shm/fk-p3-g23-shadow.* ]]
test -s snapshot/snapshot-receipt.json
[[ $(jq -c '.columns' snapshot/snapshot-receipt.json) == '[32,33,34]' ]]
live="$HOME/adynkra-runs/primal-p3-preflight.rvmCoJ/target/release/adinkra-codespace"
candidate="$HOME/adynkra-runs/primal-p3-native-g22.XpDqIM/adinkra-codespace"
map="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
printf '%s  %s\n' 1384b3e69c05bffc3838e4a1755d722e5e1d182e0b1446458c4436f3e6474d18 "$live" 9ab76d446496767e4c40dc31419904ce7f0e6bd0f25f08944ac19017381fa366 "$candidate" > binaries.sha256
sha256sum --check binaries.sha256
test /proc/1090958/exe -ef "$live"
export LC_ALL=C ADYNKRA_P3_CANARY_MAX_WORDS=2 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
run() {
  local name="$1" mode="$2" binary="$3" rc=0
  mkdir "$name"
  cp -a snapshot/. "$name/"
  date -u +%FT%TZ
  ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS="$mode" "$binary" \
    adynkra-11d-second-momentum-p3-gpu-three-prime-worker 23 "$map" "$name" 0 21474836480 \
    >"$name/outer.log" 2>&1 || rc=$?
  if ! grep -q 'intentional p3 three-prime stop after durable checkpoint' "$name/outer.log"; then
    tail -40 "$name/outer.log"; echo "unexpected return $rc"; return 2
  fi
  jq -c '{next_word_ordinal,next_batch_ordinal}' "$name/jobs/p3-g23-mp012/checkpoint.json"
}
run base1 0 "$candidate"
run fast1 1 "$candidate"
python3 compare_p3_fast_raw_accounting.py . base1 fast1 --group 23 --variant native-atomics > paired.json.tmp
mv paired.json.tmp paired.json
run production 0 "$live"
python3 compare_p3_fast_raw_accounting.py . base1 fast1 production --group 23 --variant native-atomics > production-parity.json.tmp
mv production-parity.json.tmp production-parity.json
date -u +%FT%TZ > finished_utc
