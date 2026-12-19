#!/usr/bin/env bash
# Bounded canonical tail-bank validation, never pointed at an active output tree.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-p3-compact-tail-canaries.* ]]
readonly tested="$1" canonical_manifest="$2" maps="$3"
[[ "$tested" = /mnt/data/fk-p2-compact-integrated.* && "$canonical_manifest" = /mnt/data/fk-resume-*/probe-output/p3-production-manifest.json ]]
readonly exe="$tested/target/release/adinkra-codespace"
test -d "$maps"
printf '%s  %s\n' 9e37347ef679e4d991161709344b5f998c71296c89ca26a11bdd31b8c1fbfd7e "$exe" > binary.sha256
printf '%s  %s\n' 69e105d5c01168c871a28d5940037c0f37dba5f86ee50ec428f37ad45c5e61a3 "$canonical_manifest" > manifest.sha256
sha256sum -c binary.sha256 manifest.sha256
(cd "$tested"; sha256sum -c cold-parity.sha256)
test "$(wc -l < late-bank.sha256)" -eq 36
sha256sum -c late-bank.sha256
export LC_ALL=C ADYNKRA_P3_FAST_RAW_ACCOUNTING=0 ADYNKRA_P3_GPU_I128_PACK=0 ADYNKRA_P3_CANARY_MAX_WORDS=2
unset ADYNKRA_P3_CANARY_MAX_BATCHES ADYNKRA_GPU_SPARSE_LEADING_HOOK

run() {
    local group="$1" mode="$2" path="group-$1/$2" rc=0 free
    free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')
    test "$free" -ge 9500
    mkdir "$path"
    cp -- "$canonical_manifest" "$path/p3-production-manifest.json"
    export ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS="$mode" ADYNKRA_P3_COMPACT_LEADING="$mode"
    printf '%s group=%s mode=%s free_mib=%s\n' "$(date -u +%FT%TZ)" "$group" "$mode" "$free" >> cases.log
    "$exe" adynkra-11d-second-momentum-p3-gpu-three-prime-worker "$group" "$maps" \
        "$PWD/$path" 0 10737418240 > "$path/worker.log" 2>&1 &
    local pid=$!
    echo "$pid" > "$path/worker.pid"
    wait "$pid" || rc=$?
    echo "$rc" > "$path/worker.exit"
    grep -q 'intentional p3 three-prime stop after durable checkpoint' "$path/worker.log"
    test "$rc" -ne 0
}

mkdir group-32 group-36
# Reverse the order on the second actual tail bank to avoid fixed-order bias.
run 32 0
run 32 1
run 36 1
run 36 0
date -u +%FT%TZ > finished_utc
