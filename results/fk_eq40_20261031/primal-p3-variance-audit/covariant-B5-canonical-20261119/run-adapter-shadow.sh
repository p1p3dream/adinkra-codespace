#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C ADYNKRA_FK_B5_10001_CORRECTED=1 ADYNKRA_GPU_CACHE_PREPARED_PBW=1
maps="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
orig="$HOME/adynkra-runs/primal-p3-preflight.rvmCoJ"
bin=target/release/adinkra-codespace
for i in $(seq 1 150); do
  test -s build.exit && break
  if ! kill -0 "$(cat build.pid)" 2>/dev/null; then echo 'build process missing'; exit 1; fi
  sleep 3
done
test "$(cat build.exit)" = 0
grep -aq 'ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS' "$bin"
worker() {
  local groups="$1" root="$2" mode="$3" log="$4"
  ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS="$mode" "$bin" \
    adynkra-11d-second-momentum-p3-gpu-three-prime-worker "$groups" "$maps" \
    "$root/probe-output" 0 15032385536 > "$log" 2>&1
}
worker '0,16' plain 0 plain.log
worker '0,16' fast 1 faster.log
"$HOME/openlifu-env/bin/python" audit/compare-adapter-canary.py "$orig" . audit/ref > audit/canary.json.tmp
mv audit/canary.json.tmp audit/canary.json
worker '14,17' fast 1 added-short.log
worker '15' fast 1 added-long.log
date -u +%FT%TZ > finished_utc
