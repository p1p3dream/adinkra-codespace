#!/usr/bin/env bash
set -euo pipefail
for _ in $(seq 1 180); do
  if test -f finished_utc; then break; fi
  ps -p $(cat control.pid) -o stat= | grep -Evq '^Z'
  sleep 5
done
test -f finished_utc
test $(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits) -ge 9500
export LC_ALL=C ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
export ADYNKRA_P3_COMPACT_LEADING=1 ADYNKRA_P3_GPU_I128_PACK=0
unset ADYNKRA_P3_CANARY_MAX_WORDS ADYNKRA_P3_CANARY_MAX_BATCHES ADYNKRA_GPU_SPARSE_LEADING_HOOK
mkdir cold
target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-three-prime-worker 0 ~/adynkra-runs/second-momentum-full-maps-composite-20260824 $PWD/cold/probe-output 0 10737418240 > cold/worker.log 2>&1 &
pid=$!
echo $pid > cold/worker.pid
wait $pid
python3 verify_p3_compact_cold_publication.py cold '/mnt/data/fk-resume-20261119.d84iRB' > cold-parity.json.tmp
mv cold-parity.json.tmp cold-parity.json
sha256sum cold-parity.json > cold-parity.sha256
date -u +%FT%TZ > cold-verified_utc
