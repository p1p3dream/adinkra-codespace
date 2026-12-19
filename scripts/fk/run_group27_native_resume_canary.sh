#!/usr/bin/env bash
# Three-lane native resume test. All writes are in a private snapshot.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-g27-native-resume.* ]]
readonly source="$1" pid="$2" candidate="$3" map="$4"
[[ "$source" = /mnt/data/*/probe-output && "$pid" = 39315 ]]
readonly candidate_sha=9ab76d446496767e4c40dc31419904ce7f0e6bd0f25f08944ac19017381fa366
printf '%s  %s\n' "$candidate_sha" "$candidate" > candidate.sha256
sha256sum -c candidate.sha256
python3 snapshot_live_canonical_p3.py "$source" snapshot --group 27 --worker-pid "$pid"
[[ $(jq -c '.columns' snapshot/snapshot-receipt.json) == '[41,42,43]' ]]
live=$(readlink -f "/proc/$pid/exe")
test "$live" -ef "/proc/$pid/exe"
current=$(sha256sum "$live" | awk '{print $1}')
test "$current" = "$(jq -r '.source_executable_sha256' snapshot/snapshot-receipt.json)"
printf '%s  %s\n' "$current" "$live" > production.sha256
unset ADYNKRA_P3_CANARY_MAX_BATCHES
export LC_ALL=C ADYNKRA_P3_CANARY_MAX_WORDS=2 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
base_word=$(jq -r '.next_word' snapshot/snapshot-receipt.json)
run() {
    local label="$1" mode="$2" binary="$3" rc=0
    mkdir "$label"
    cp -a snapshot/. "$label/"
    date -u +%FT%TZ
    ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS="$mode" "$binary" \
        adynkra-11d-second-momentum-p3-gpu-three-prime-worker 27 "$map" "$PWD/$label" 0 21474836480 \
        >"$label/outer.log" 2>&1 || rc=$?
    grep -q 'intentional p3 three-prime stop after durable checkpoint' "$label/outer.log" || {
        tail -40 "$label/outer.log"; echo "unexpected worker exit $rc"; return 2;
    }
    test "$(jq -r '.next_word_ordinal' "$label/jobs/p3-g27-mp012/checkpoint.json")" -eq "$((base_word+2))"
}
run baseline 0 "$candidate"
run fast_native 1 "$candidate"
run production 0 "$live"
python3 compare_p3_fast_raw_accounting.py . baseline fast_native production --group 27 --variant native-atomics > resume-parity.json.tmp
mv resume-parity.json.tmp resume-parity.json
sha256sum resume-parity.json snapshot/snapshot-receipt.json > receipt.sha256
date -u +%FT%TZ > finished_utc
