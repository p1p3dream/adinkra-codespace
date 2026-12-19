#!/usr/bin/env bash
# Replay in the snapshot workspace. The live binary is read-only; the output is not live.
set -euo pipefail
live="$HOME/adynkra-runs/primal-p3-preflight.rvmCoJ"
map="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
export LC_ALL=C ADYNKRA_P3_CANARY_MAX_WORDS=2 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
export ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=0
test -x "$live/target/release/adinkra-codespace"
test -s paired-repeats.json
read -r want _ < binaries.sha256
test "$(sha256sum /proc/1090958/exe | cut -d' ' -f1)" = "$want"
test "$(sha256sum "$live/target/release/adinkra-codespace" | cut -d' ' -f1)" = "$want"
mkdir production
cp -a snapshot/. production/
rc=0
"$live/target/release/adinkra-codespace" adynkra-11d-second-momentum-p3-gpu-three-prime-worker \
  22 "$map" production 0 21474836480 > production/outer.log 2>&1 || rc=$?
if ! grep -q "intentional p3 three-prime stop after durable checkpoint" production/outer.log; then
  tail -45 production/outer.log
  echo "unexpected return $rc"
  exit 2
fi
python3 compare_p3_fast_raw_accounting.py . base1 fast1 fast2 base2 production --group 22 --variant native-atomics > production-parity.json.tmp
mv production-parity.json.tmp production-parity.json
date -u +%FT%TZ
