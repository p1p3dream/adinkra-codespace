#!/usr/bin/env bash
set -euo pipefail
base=$HOME/adynkra-runs/primal-p3-preflight.rvmCoJ
map=$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824
while [[ ! -s native-fold/compiled_utc ]]; do
    [[ -d /proc/$(cat native-fold/build.pid) ]] || { tail -40 native-fold/build.log; exit 2; }
    sleep 2
done
export ADYNKRA_P3_CANARY_MAX_WORDS=2 LC_ALL=C
case_run() {
    local name="$1" bin="$2"
    mkdir "$name"
    cp -a snapshot/. "$name/"
    echo "$(date -u +%FT%TZ) resume $name"
    local rc
    set +e
    "$bin" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 20 "$map" "$name" 0 21474836480 >"$name/run.log" 2>&1
    rc=$?
    set -e
    if ((rc!=0)); then
        grep -q "intentional p3 three-prime stop after durable checkpoint" "$name/run.log"
    fi
    jq -c '{next_word_ordinal,next_batch_ordinal,ms:.primes[0].kernel_milliseconds}' "$name/jobs/p3-g20-mp012/checkpoint.json"
}
case_run native-1 native-fold/target/release/adinkra-codespace
case_run old-2 "$base/target/release/adinkra-codespace"
case_run native-2 native-fold/target/release/adinkra-codespace
python3 verify_resume_compare.py . native-1 old-2 native-2 > native-comparison.json
date -u +%FT%TZ >native-finished-utc
