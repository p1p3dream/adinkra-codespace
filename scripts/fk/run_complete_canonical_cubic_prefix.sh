#!/usr/bin/env bash
# Private producer for full merged cubic rows. Do not write to legacy checkpoints.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-complete-canonical-cubic.* && $# == 1 ]]
readonly canary_pid="$1"
while kill -0 "$canary_pid" 2>/dev/null; do
    stat=$(ps -p "$canary_pid" -o stat= || :)
    [[ -n "$stat" && "$stat" != Z* && "$stat" != X* ]] || break
    sleep 10
done
test "$(cat controller.exit)" = 0
sha256sum -c built.sha256 control-inputs.sha256 complete-cubic-prefix-inputs.sha256
jq -e '.replays|length==1 and .[0].block_kernel and .[0].whole_group and .[0].ordinals==[0]' canary-replay.json >/dev/null
jq -e '.replays|length==1 and .[0].block_kernel and .[0].words==[0,1] and
    .[0].ordinals==[11,12,13]' three-lane-replay.json >/dev/null
readonly cap=4563402752
readonly cli=adynkra-11d-second-momentum-p3-gpu-cubic-stream
readonly maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK=1 ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1
unset ADYNKRA_GPU_CANONICAL_LEADING_PAIRS ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING
unset ADYNKRA_GPU_RESIDENT_LEADING_HOOK ADYNKRA_GPU_SPARSE_LEADING_HOOK
unset ADYNKRA_FK_B5_10001_CORRECTED ADYNKRA_FK_X5_TRANSVERSE_VECTOR

rank_pairs=()
for i in {0..4}; do
    paths=(complete-prefix/cubic-g0"$i"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    rank_pairs+=(--pair "${paths[0]}" "complete-prefix/terminal-g$i.json")
done
for i in {5..9}; do
    out="complete-merged-g$i"
    test ! -e "$out" && test ! -e "$out.log"
    while true; do
        free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits)
        [[ $free -ge $((cap/1048576+1084)) ]] && break
        sleep 15
    done
    printf '%s group=%s gpu_free_mib=%s\n' "$(date -u +%FT%TZ)" "$i" "$free"
    /usr/bin/time -f '%e %U %S' -o "$out.time" target/release/adinkra-codespace \
        "$cli" "$i" "$maps" "$out" all 0 "$cap" > "$out.log" 2>&1
    paths=("$out"/cubic-g0"$i"-w*.json)
    [[ ${#paths[@]} == 1 && -f "${paths[0]}" ]]
    rank_pairs+=(--pair "${paths[0]}" "complete-prefix/terminal-g$i.json")
    # Preserve the full rows even if they do not raise the rank as expected.
    if ! python3 seal_complete_canonical_cubic_prefix.py "prefix-through-g$i.json" "${rank_pairs[@]}" > "prefix-through-g$i.log" 2>&1; then
        printf '%s group=%s has full output but failed the source or rank audit\n' "$(date -u +%FT%TZ)" "$i"
        exit 4
    fi
    jq -c '{columns, ranks:(.by_prime|map_values(.rank))}' "prefix-through-g$i.json"
done
date -u +%FT%TZ > complete-prefix-finished.utc
