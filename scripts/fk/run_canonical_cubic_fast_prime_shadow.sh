#!/usr/bin/env bash
# Match the exact resident cubic block on one archived three-column word.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-cubic-fast-prime-shadow.* && $# == 0 ]]
test "$(cat build-with-inputs.exit)" = 0
sha256sum -c built.sha256
readonly maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
readonly cap=4563402752
readonly binary=target/release/adinkra-codespace
readonly cmd=adynkra-11d-second-momentum-p3-gpu-cubic-stream
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1
export ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK=1
unset ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES ADYNKRA_GPU_PRUNE_CANONICAL_WORDS
unset ADYNKRA_FK_B5_10001_CORRECTED ADYNKRA_FK_X5_TRANSVERSE_VECTOR ADYNKRA_FK_X5_TRANSVERSE_PAIR
for j in 0 1 2 3; do
    mode=0
    if [[ $j == 1 || $j == 2 ]]; then mode=1; fi
    tag="g08-word0-abba-$j"
    test ! -e "$tag"
    ADYNKRA_GPU_CANONICAL_CUBIC_FAST_PRIME="$mode" \
        /usr/bin/time -f '%e %U %S' -o "$tag.time" \
        "$binary" "$cmd" 8 "$maps" "$tag" 0:1 0 "$cap" > "$tag.log" 2>&1
    if [[ $j != 0 ]]; then
        cmp g08-word0-abba-0/cubic-g08-w00000-00001.rows "$tag/cubic-g08-w00000-00001.rows"
    fi
    printf '%s fast_prime=%s wall=' "$tag" "$mode"
    cat "$tag.time"
done
