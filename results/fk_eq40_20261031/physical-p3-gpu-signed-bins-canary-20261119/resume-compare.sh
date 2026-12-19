#!/usr/bin/env bash
set -euo pipefail
base=$HOME/adynkra-runs/primal-p3-preflight.rvmCoJ
map=$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824
while [[ ! -s compiled_utc ]]; do
    [[ -d /proc/$(cat build.pid) ]] || { tail -40 build.log; exit 2; }
    sleep 3
done
export ADYNKRA_P3_CANARY_MAX_WORDS=2 LC_ALL=C ADYNKRA_P3_REPORT_BIN_POLICY=1
case_run() {
    local name="$1" bin="$2" wide="$3"
    mkdir "$name"
    cp -a snapshot/. "$name/"
    echo "$(date -u +%FT%TZ) resume $name"
    local rc
    set +e
    ADYNKRA_P3_FORCE_WIDE_BINS="$wide" "$bin" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 20 "$map" "$name" 0 21474836480 >"$name/run.log" 2>&1
    rc=$?
    set -e
    if ((rc!=0)); then
        grep -q "intentional p3 three-prime stop after durable checkpoint" "$name/run.log"
    fi
    jq -c '{next_word_ordinal,next_batch_ordinal,ms:.primes[0].kernel_milliseconds}' "$name/jobs/p3-g20-mp012/checkpoint.json"
}
case_run old "$base/target/release/adinkra-codespace" 0
case_run compact target/release/adinkra-codespace 0
case_run wide target/release/adinkra-codespace 1
date -u +%FT%TZ >finished_utc
