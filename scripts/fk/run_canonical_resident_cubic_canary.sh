#!/usr/bin/env bash
# Fixed-map canary. Publish only to this private run directory.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-complete-canonical-cubic.* && ( $# == 1 || $# == 2 ) ]]
readonly build_pid="$1"
readonly block="${2:-0}"
[[ "$block" == 0 || "$block" == 1 ]]
while kill -0 "$build_pid" 2>/dev/null; do
    stat=$(ps -p "$build_pid" -o stat= || :)
    [[ -n "$stat" && "$stat" != Z* && "$stat" != X* ]] || break
    sleep 4
done
test "$(cat build.exit)" = 0
sha256sum -c built.sha256
sha256sum -c control-inputs.sha256
readonly maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
readonly binary=target/release/adinkra-codespace
readonly cli=adynkra-11d-second-momentum-p3-gpu-cubic-stream
readonly cap=3758096384
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
unset ADYNKRA_GPU_CANONICAL_LEADING_PAIRS ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING
unset ADYNKRA_GPU_RESIDENT_LEADING_HOOK ADYNKRA_GPU_SPARSE_LEADING_HOOK
unset ADYNKRA_FK_B5_10001_CORRECTED ADYNKRA_FK_X5_TRANSVERSE_VECTOR
unset ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK
if ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=0 \
   "$binary" "$cli" 0 "$maps" reject-missing-flag all 0 "$cap" > reject-missing-flag.log 2>&1; then
    echo "Missing resident cubic flag was accepted" >&2
    exit 3
fi
grep -q 'resident canonical cubic requires the canonical cubic-only command and flag' reject-missing-flag.log

run() {
    local tag="$1" group="$2" range="$3" mode="$4" tile="${5:-0}" free
    while :; do
        free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits)
        [[ $free -ge $((cap/1048576+1084)) ]] && break
        sleep 10
    done
    test ! -e "$tag" && test ! -e "$tag.log"
    printf '%s %s gpu_free_mib=%s\n' "$(date -u +%FT%TZ)" "$tag" "$free"
    ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK="$tile" ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC="$mode" \
        ADYNKRA_GPU_RESIDENT_CUBIC_HOOK="$mode" \
        /usr/bin/time -f '%e %U %S' -o "$tag.time" \
        "$binary" "$cli" "$group" "$maps" "$tag" "$range" 0 "$cap" > "$tag.log" 2>&1
}

readonly stem=cubic-g00-w00000-00006.json
if [[ "$block" == 0 ]]; then
    run expanded0 0 all 0
    run resident0 0 all 1
    python3 verify_canonical_resident_cubic.py canary-replay.json archive-reference.json \
        --paired "expanded0/$stem" "resident0/$stem"
else
    run expanded0 0 all 0
    run block0 0 all 1 1
    python3 verify_canonical_resident_cubic.py canary-replay.json archive-reference.json \
        --block-paired "expanded0/$stem" "block0/$stem"
    # Reverse the order on a three-column input. This exercises the larger
    # CUDA context and the resident lane-to-literal-row address calculation.
    run block8 8 0:1 1 1
    run expanded8 8 0:1 0
    readonly stem8=cubic-g08-w00000-00001.json
    python3 verify_canonical_resident_cubic.py three-lane-replay.json archive-reference.json \
        --block-paired "expanded8/$stem8" "block8/$stem8"
fi
date -u +%FT%TZ > canary-finished.utc
