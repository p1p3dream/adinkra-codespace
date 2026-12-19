#!/usr/bin/env bash
set -euo pipefail
dir=native-sanitizers
map=$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824
bin="$PWD/native-fold/target/release/adinkra-codespace"
sanitizer=/usr/local/cuda/bin/compute-sanitizer
export ADYNKRA_P3_CANARY_MAX_WORDS=1 LC_ALL=C
mkdir "$dir"

run_check() {
    local tag="$1" tool="$2" kernel="$3" count="$4" rc=0
    mkdir "$dir/$tag"
    cp -a snapshot/. "$dir/$tag/"
    echo "$(date -u +%FT%TZ) $tag"
    "$sanitizer" --tool "$tool" --kernel-name "kns=$kernel" \
        --launch-count "$count" --error-exitcode 99 \
        --log-file "$dir/$tag.san.log" "$bin" \
        adynkra-11d-second-momentum-p3-gpu-three-prime-worker \
        20 "$map" "$dir/$tag" 0 21474836480 >"$dir/$tag.run.log" 2>&1 || rc=$?
    [[ "$rc" != 99 ]]
    grep -q 'intentional p3 three-prime stop after durable checkpoint' "$dir/$tag.run.log"
    grep -E 'ERROR SUMMARY: 0 errors|RACECHECK SUMMARY: 0 hazards' "$dir/$tag.san.log"
    [[ "$(jq -r .next_word_ordinal "$dir/$tag/jobs/p3-g20-mp012/checkpoint.json")" == 431 ]]
}
run_check native-memcheck-convert memcheck convert_p3_three_prime_output 2
run_check native-memcheck-contract memcheck accumulate_p3_three_prime_multicol_kernel 1
run_check native-synccheck synccheck accumulate_p3_three_prime_multicol_kernel 1
run_check native-racecheck racecheck accumulate_p3_three_prime_multicol_kernel 1
date -u +%FT%TZ >"$dir/finished_utc"
