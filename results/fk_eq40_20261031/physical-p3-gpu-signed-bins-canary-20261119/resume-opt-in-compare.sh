#!/usr/bin/env bash
set -euo pipefail
map=$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824
while [[ ! -s native-optin/compiled_utc ]]; do
    [[ -d /proc/$(cat native-optin/build.pid) ]] || { tail -40 native-optin/build.log; exit 2; }
    sleep 2
done
export ADYNKRA_P3_CANARY_MAX_WORDS=2 LC_ALL=C
case_run() {
    local name="$1" option="$2" rc=0
    mkdir "$name"
    cp -a snapshot/. "$name/"
    echo "$(date -u +%FT%TZ) resume $name"
    ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS="$option" native-optin/target/release/adinkra-codespace \
        adynkra-11d-second-momentum-p3-gpu-three-prime-worker \
        20 "$map" "$name" 0 21474836480 >"$name/run.log" 2>&1 || rc=$?
    ((rc == 0)) || grep -q "intentional p3 three-prime stop after durable checkpoint" "$name/run.log"
    jq -c '{next_word_ordinal,next_batch_ordinal,ms:.primes[0].kernel_milliseconds,p3_resident_bytes:.primes[0].device_resident_bytes}' "$name/jobs/p3-g20-mp012/checkpoint.json"
}
case_run opt-out 0
case_run opt-in 1
python3 verify_resume_compare.py . opt-out opt-in >opt-in-comparison.json
python3 - <<'PY'
import json
base='jobs/p3-g20-mp012/checkpoint.json'
a,b=(json.load(open(f'{kind}/{base}'))['primes'][0]['device_resident_bytes'] for kind in ('opt-out','opt-in'))
assert b-a==428212224, (a,b)
json.dump({'default_resident_bytes':a,'opt_in_resident_bytes':b,'additional_bytes':b-a},open('opt-in-resident.json','w'))
PY
date -u +%FT%TZ >opt-in-finished-utc
