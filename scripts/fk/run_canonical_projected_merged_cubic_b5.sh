#!/usr/bin/env bash
# Certified merged cubic projections on the repaired B5 columns only.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-complete-canonical-cubic-projection.* && $# == 1 ]]
readonly canary="$1"
while kill -0 "$canary" 2>/dev/null; do
    st=$(ps -p "$canary" -o stat= || :)
    [[ -n "$st" && "$st" != Z* && "$st" != X* ]] || break
    sleep 6
done
test "$(cat controller.exit)" = 0
test -s projection-canaries-finished.utc
jq -e '[.cases[].group]==[0,36,16] and all(.cases[]; .outside_projection_zero) and
       .cases[1].words==[0,2] and .cases[1].retained_words_by_lane==[1] and
       .cases[2].words==[0,1]' canaries.json >/dev/null
sha256sum -c built.sha256 projection-inputs.sha256 b5-work-inputs.sha256
readonly binary=target/release/adinkra-codespace
readonly cli=adynkra-11d-second-momentum-p3-gpu-cubic-stream
readonly maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
readonly cap=4563402752
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1
export ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK=1 ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES=0,1,10,20,75,120
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 ADYNKRA_FK_B5_10001_CORRECTED=1
unset ADYNKRA_GPU_CANONICAL_LEADING_PAIRS ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING
unset ADYNKRA_GPU_RESIDENT_LEADING_HOOK ADYNKRA_GPU_SPARSE_LEADING_HOOK ADYNKRA_FK_X5_TRANSVERSE_VECTOR
unset ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT

args=()
for g in {0..4}; do
    paths=(complete-prefix/cubic-g0"$g"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    args+=(--source "${paths[0]}" "complete-prefix/terminal-g$g.json" -)
done
for g in {10..17}; do
    out="selected$g"
    if [[ "$g" != 16 ]]; then
        test ! -e "$out" && test ! -e "$out.log"
        ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT=1 "$binary" "$cli" "$g" "$maps" ledger all 0 "$cap" \
            > "preflight-$g.log" 2>&1
        while true; do
            free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits)
            [[ $free -ge $((cap/1048576+1084)) ]] && break
            sleep 12
        done
        printf '%s projected_repaired_B5_group=%s gpu_free_mib=%s\n' "$(date -u +%FT%TZ)" "$g" "$free"
        /usr/bin/time -f '%e %U %S' -o "$out.time" "$binary" "$cli" "$g" "$maps" "$out" all 0 "$cap" \
            > "$out.log" 2>&1
    fi
    paths=("$out"/cubic-g"$g"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    args+=(--source "${paths[0]}" "complete-prefix/terminal-g$g.json" "ledger/pair-support-g$g.json")
    python3 seal_canonical_projected_merged_cubic_rank.py "selected-B5-through-$g.json" manifest.json \
        b5-canonical-reference.json --triples 0 1 10 20 75 120 "${args[@]}"
    jq -c '{columns,ranks:(.by_prime|map_values(.rank))}' "selected-B5-through-$g.json"
done
date -u +%FT%TZ > projection-b5-finished.utc
