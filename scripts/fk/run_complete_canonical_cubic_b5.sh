#!/usr/bin/env bash
# Continue the private merged cubic pipeline through all eight repaired B5 paths.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-complete-canonical-cubic.* && $# == 1 ]]
readonly prior_pid="$1"
while kill -0 "$prior_pid" 2>/dev/null; do
    stat=$(ps -p "$prior_pid" -o stat= || :)
    [[ -n "$stat" && "$stat" != Z* && "$stat" != X* ]] || break
    sleep 20
done
test "$(cat prefix-controller.exit)" = 0
test -s complete-prefix-finished.utc
jq -e '.columns==[range(0;15)] and all(.by_prime[]; .rank==15)' prefix-through-g9.json >/dev/null
sha256sum -c built.sha256 control-inputs.sha256 complete-cubic-prefix-inputs.sha256 b5-prefix-inputs.sha256
readonly cap=4563402752
readonly cli=adynkra-11d-second-momentum-p3-gpu-cubic-stream
readonly maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK=1 ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1
export ADYNKRA_FK_B5_10001_CORRECTED=1
unset ADYNKRA_GPU_CANONICAL_LEADING_PAIRS ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING
unset ADYNKRA_GPU_RESIDENT_LEADING_HOOK ADYNKRA_GPU_SPARSE_LEADING_HOOK ADYNKRA_FK_X5_TRANSVERSE_VECTOR
rank_pairs=()
for i in {0..9}; do
    directory=complete-prefix
    if [[ "$i" -ge 5 ]]; then directory="complete-merged-g$i"; fi
    paths=("$directory"/cubic-g0"$i"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    rank_pairs+=(--pair "${paths[0]}" "complete-prefix/terminal-g$i.json")
done
for i in {10..17}; do
    out="complete-merged-g$i"
    test ! -e "$out" && test ! -e "$out.log"
    while true; do
        free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits)
        [[ $free -ge $((cap/1048576+1084)) ]] && break
        sleep 15
    done
    printf '%s repaired_B5_group=%s gpu_free_mib=%s\n' "$(date -u +%FT%TZ)" "$i" "$free"
    /usr/bin/time -f '%e %U %S' -o "$out.time" target/release/adinkra-codespace \
        "$cli" "$i" "$maps" "$out" all 0 "$cap" > "$out.log" 2>&1
    paths=("$out"/cubic-g"$i"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    rank_pairs+=(--pair "${paths[0]}" "complete-prefix/terminal-g$i.json")
    python3 seal_complete_canonical_cubic_b5_prefix.py "prefix-through-g$i.json" b5-canonical-reference.json \
        "${rank_pairs[@]}" > "prefix-through-g$i.log" 2>&1
    jq -c '{columns, ranks:(.by_prime|map_values(.rank))}' "prefix-through-g$i.json"
done
date -u +%FT%TZ > b5-prefix-finished.utc
