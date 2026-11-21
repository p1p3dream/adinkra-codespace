#!/usr/bin/env bash
# Complete the missing leading-only group while its full cubic owner continues.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-compact-resident.* && $# == 8 ]]
readonly projected="$1" prior="$2" canonical="$3" full30="$4" forward="$5"
readonly forward_control="$6" tail_control="$7" maps="$8"
test -d "$maps"
readonly artifact=leading-g30-w00000-00752
readonly target=compact-tail-candidate
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
sha256sum -c built.sha256
sha256sum -c "$projected/late-bank.sha256"
jq -e '.replays|length==1 and .[0].group==36 and .[0].checked_algebraic_fields_identical' \
    compact-resident-full-g36.json >/dev/null
jq -e '.matched|length==3 and all(.[];.rows_byte_identical)' \
    "$prior/pruned-calibration-three-tranches.json" >/dev/null
ledger="$prior/pair-support-three-tranches/pair-support-g30.json"
expected=$(jq -r '.support_files_sha256["pair-support-g30.json"]' "$prior/pruned-calibration-three-tranches.json")
printf '%s  %s\n' "$expected" "$ledger" | sha256sum -c -
jq -e '.ordinals==[48,49,50] and .pairs==[0,1,20] and
    all(.lanes[];.word_count==752 and (.retained_word_ordinals|length)==76)' "$ledger" >/dev/null
readonly private_status="$full30/probe-output/jobs/p3-g30-mp012/status.json"
readonly original_status="$canonical/probe-output/jobs/p3-g30-mp012/status.json"
complete() {
    if [[ -s "$target/$artifact.json" ]]; then return 0; fi
    for s in "$private_status" "$original_status"; do
        if [[ -s "$s" ]] && jq -e '.state=="succeeded" and .event=="terminal"' "$s" >/dev/null; then return 0; fi
    done
    return 1
}
live() {
    local st
    st=$(ps -p "$1" -o stat= || true)
    [[ -n "$st" && "$st" != Z* && "$st" != X* ]]
}
# Leave the cubic handoff and the already queued leading tail alone.
while [[ ! -s "$forward/forward-worker.json" ]] && live "$forward_control"; do
    complete && exit 0
    sleep 10
done
while live "$tail_control"; do
    complete && exit 0
    sleep 10
done
export ADYNKRA_GPU_COMPACT_RESIDENT_LEADING=1 ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1 ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 ADYNKRA_GPU_CANONICAL_LEADING_PAIRS=0,1,20
cap=4563402752
for attempt in $(seq 1 14); do
    while true; do
        complete && exit 0
        free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits)
        [[ $free -ge $((cap/1048576+1084)) ]] && break
        sleep 12
    done
    out="group30-compact-projection-r$attempt"
    echo "$(date -u +%FT%TZ) start projected group 30 attempt=$attempt cap=$cap"
    if target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream 30 "$maps" \
            "$out" all 0 "$cap" >"$out.log" 2>&1; then
        jq -e '.ordinals==[48,49,50] and .word_start==0 and .word_end_exclusive==752
               and .next_word==752 and .compact_resident_leading_hook' "$out/$artifact.json" >/dev/null
        ln "$out/$artifact.rows" "$target/"
        ln "$out/$artifact.json" "$target/"
        echo "$(date -u +%FT%TZ) published complete projected group 30"
        exit 0
    fi
    if ! grep -Eq 'persistent sparse workspace exceeds configured hard cap|insufficient CUDA memory for persistent sparse workspace' "$out.log"; then
        tail -15 "$out.log"
        exit 2
    fi
    need=$(sed -nE 's/.*resident=([0-9]+) additional=([0-9]+) cap=([0-9]+).*/\1 \2/p' "$out.log"|tail -1)
    if [[ -z "$need" ]]; then
        # Shared-device headroom failure is not evidence that the cap is too small.
        sleep 20
        continue
    fi
    read -r resident additional <<<"$need"
    wanted=$(( (resident+additional+1073741824+268435455)/268435456*268435456 ))
    [[ $wanted -gt $cap ]] || wanted=$((cap+268435456))
    if [[ $wanted -gt 8053063680 ]]; then
        echo "projection requires more than the 7.5-GiB checked cap; full cubic owner unchanged"
        exit 3
    fi
    cap=$wanted
done
exit 4
