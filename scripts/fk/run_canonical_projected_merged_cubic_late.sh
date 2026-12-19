#!/usr/bin/env bash
# Reuse the repaired-B5 slot for both independent late reciprocal banks.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-complete-canonical-cubic-projection.* && $# == 1 ]]
readonly prior="$1"
while kill -0 "$prior" 2>/dev/null; do
    st=$(ps -p "$prior" -o stat= || :)
    [[ -n "$st" && "$st" != Z* && "$st" != X* ]] || break
    sleep 10
done
test "$(cat b5-controller.exit)" = 0
test -s projection-b5-finished.utc
jq -e '.columns==[0,1,2,3,4,15,16,17,18,19,20,21,22] and (.source_receipts|length)==13' \
  selected-B5-through-17.json >/dev/null
sha256sum -c built.sha256 projection-inputs.sha256 late-projection-inputs.sha256
readonly binary=target/release/adinkra-codespace
readonly cli=adynkra-11d-second-momentum-p3-gpu-cubic-stream
readonly maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
readonly cap=4563402752 triples=0,1,10,20,75,120
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1 ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
unset ADYNKRA_GPU_CANONICAL_LEADING_PAIRS ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING
unset ADYNKRA_GPU_RESIDENT_LEADING_HOOK ADYNKRA_GPU_SPARSE_LEADING_HOOK ADYNKRA_FK_X5_TRANSVERSE_VECTOR
unset ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT ADYNKRA_FK_B5_10001_CORRECTED
unset ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES ADYNKRA_GPU_PRUNE_CANONICAL_WORDS

run() {
    local name="$1" group="$2" interval="$3" projected="$4" free
    test ! -e "$name" && test ! -e "$name.log"
    while true; do
        free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits)
        [[ $free -ge $((cap/1048576+1084)) ]] && break
        sleep 12
    done
    printf '%s %s group=%s gpu_free_mib=%s\n' "$(date -u +%FT%TZ)" "$name" "$group" "$free"
    if [[ "$projected" == 1 ]]; then
        ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES="$triples" ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 \
            /usr/bin/time -f '%e %U %S' -o "$name.time" "$binary" "$cli" "$group" "$maps" "$name" "$interval" 0 "$cap" > "$name.log" 2>&1
    else
        /usr/bin/time -f '%e %U %S' -o "$name.time" "$binary" "$cli" "$group" "$maps" "$name" "$interval" 0 "$cap" > "$name.log" 2>&1
    fi
}

ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES="$triples" ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT=1 \
    "$binary" "$cli" 32 "$maps" ledger all 0 "$cap" > preflight-32.log 2>&1
run full32 32 0:2 0
run selected32-control 32 0:2 1
python3 verify_canonical_projected_merged_cubic.py second-bank-control.json b5-canonical-reference.json \
  --pair full32/cubic-g32-w00000-00002.json selected32-control/cubic-g32-w00000-00002.json ledger/pair-support-g32.json
jq -e '.cases[0].retained_words_by_lane==[1,1]' second-bank-control.json >/dev/null

args=(--routed-selection routed/selection.json --routed-seal routed/full-raw-joint-minor-local.json
      --routed-manifest routed/p3-production-manifest.json)
for g in {0..4}; do
    paths=(complete-prefix/cubic-g0"$g"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    args+=(--source "${paths[0]}" "complete-prefix/terminal-g$g.json" -)
done
for g in {10..17}; do
    paths=("selected$g"/cubic-g"$g"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    args+=(--source "${paths[0]}" "complete-prefix/terminal-g$g.json" "ledger/pair-support-g$g.json")
done
for g in 32 36; do
    run "selected$g-complete" "$g" all 1
    paths=("selected$g-complete"/cubic-g"$g"-w*.json)
    old=(routed/leading-g"$g"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" && ${#old[@]} == 1 && -f "${old[0]}" ]]
    args+=(--source "${paths[0]}" "${old[0]}" "ledger/pair-support-g$g.json")
    python3 seal_late_canonical_projected_merged_cubic_rank.py "selected-late-through-$g.json" manifest.json \
       b5-canonical-reference.json --triples 0 1 10 20 75 120 "${args[@]}"
    jq -c '{columns,ranks:(.by_prime|map_values(.rank))}' "selected-late-through-$g.json"
done
date -u +%FT%TZ > projection-late-finished.utc
