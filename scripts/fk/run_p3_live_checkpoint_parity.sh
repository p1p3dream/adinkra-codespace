#!/usr/bin/env bash
# Independent short resume from a current live checkpoint. No live root writes.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-p3-live-checkpoint-parity.* ]]
readonly canonical="$1" current_owner="$2" group="$3" tested="$4" maps="$5" legacy_sha="$6"
[[ "$canonical" = /mnt/data/fk-resume-*/probe-output && "$tested" = /mnt/data/fk-p2-compact-integrated.* ]]
readonly legacy=$(readlink -e "/proc/$current_owner/exe")
readonly candidate="$tested/target/release/adinkra-codespace"
printf '%s  %s\n' "$legacy_sha" "$legacy" > legacy.sha256
printf '%s  %s\n' 9e37347ef679e4d991161709344b5f998c71296c89ca26a11bdd31b8c1fbfd7e "$candidate" > candidate.sha256
sha256sum -c legacy.sha256 candidate.sha256
python3 snapshot_live_canonical_p3.py "$canonical" "$PWD/snapshot" --group "$group" --worker-pid "$current_owner" > snapshot.log
jq -e --arg sha "$legacy_sha" '.source_executable_sha256 == $sha' snapshot/snapshot-receipt.json
export LC_ALL=C ADYNKRA_P3_FAST_RAW_ACCOUNTING=0 ADYNKRA_P3_GPU_I128_PACK=0 ADYNKRA_P3_CANARY_MAX_WORDS=2
unset ADYNKRA_P3_CANARY_MAX_BATCHES ADYNKRA_GPU_SPARSE_LEADING_HOOK

run() {
    local name="$1" binary="$2" fast="$3" rc=0 free
    free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')
    test "$free" -ge 9500
    mkdir "$name"
    cp -a snapshot/. "$name/"
    export ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS="$fast" ADYNKRA_P3_COMPACT_LEADING="$fast"
    local command=("$binary" adynkra-11d-second-momentum-p3-gpu-three-prime-worker "$group" "$maps"
                   "$PWD/$name" 0 10737418240)
    "${command[@]}" > "$name/worker.log" 2>&1 &
    local pid=$!
    echo "$pid" > "$name/worker.pid"
    printf '%s %s %s %s\n' "$(date -u +%FT%TZ)" "$name" "$pid" "$free" >> workers.log
    wait "$pid" || rc=$?
    echo "$rc" > "$name/worker.exit"
    grep -q 'intentional p3 three-prime stop after durable checkpoint' "$name/worker.log"
    test "$rc" -ne 0
}

run legacy "$legacy" 0
run optimized "$candidate" 1
run default "$candidate" 0
date -u +%FT%TZ > finished_utc
