#!/usr/bin/env bash
# Same-build controls for exact selected cubic monomials. Private paths only.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-complete-canonical-cubic-projection.* && $# == 1 ]]
readonly build_pid="$1"
while kill -0 "$build_pid" 2>/dev/null; do
    stat=$(ps -p "$build_pid" -o stat= || :)
    [[ -n "$stat" && "$stat" != Z* && "$stat" != X* ]] || break
    sleep 4
done
test "$(cat build.exit)" = 0
sha256sum -c built.sha256 projection-inputs.sha256
readonly maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
readonly binary=target/release/adinkra-codespace
readonly cli=adynkra-11d-second-momentum-p3-gpu-cubic-stream
readonly cap=4563402752 triples=0,1,10,20,75,120
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK=1 ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1
unset ADYNKRA_GPU_CANONICAL_LEADING_PAIRS ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING
unset ADYNKRA_GPU_RESIDENT_LEADING_HOOK ADYNKRA_GPU_SPARSE_LEADING_HOOK ADYNKRA_FK_X5_TRANSVERSE_VECTOR
unset ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES ADYNKRA_GPU_PRUNE_CANONICAL_WORDS
unset ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT ADYNKRA_FK_B5_10001_CORRECTED

for bad in '0,0' '286' '0,'; do
    if ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES="$bad" \
        "$binary" "$cli" 0 "$maps" reject-bad all 0 "$cap" > "reject-$bad.log" 2>&1; then
        echo "invalid cubic projection accepted" >&2
        exit 3
    fi
done

preflight() {
    local group="$1" b5="$2"
    ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES="$triples" ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT=1 \
        ADYNKRA_FK_B5_10001_CORRECTED="$b5" "$binary" "$cli" "$group" "$maps" ledger all 0 "$cap" \
        > "preflight-$group.log" 2>&1
}

run() {
    local name="$1" group="$2" interval="$3" projected="$4" pruned="$5" b5="$6" free
    while true; do
        free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits)
        [[ $free -ge $((cap/1048576+1084)) ]] && break
        sleep 12
    done
    test ! -e "$name" && test ! -e "$name.log"
    printf '%s %s group=%s gpu_free_mib=%s\n' "$(date -u +%FT%TZ)" "$name" "$group" "$free"
    if [[ "$projected" == 1 ]]; then
        ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES="$triples" ADYNKRA_GPU_PRUNE_CANONICAL_WORDS="$pruned" \
            ADYNKRA_FK_B5_10001_CORRECTED="$b5" /usr/bin/time -f '%e %U %S' -o "$name.time" \
            "$binary" "$cli" "$group" "$maps" "$name" "$interval" 0 "$cap" > "$name.log" 2>&1
    else
        ADYNKRA_FK_B5_10001_CORRECTED="$b5" /usr/bin/time -f '%e %U %S' -o "$name.time" \
            "$binary" "$cli" "$group" "$maps" "$name" "$interval" 0 "$cap" > "$name.log" 2>&1
    fi
}

run full0 0 all 0 0 0
run selected0 0 all 1 0 0
preflight 36 0
run selected36 36 0:2 1 1 0
run full36 36 0:2 0 0 0
preflight 16 1
run full16 16 all 0 0 1
run selected16 16 all 1 1 1
python3 verify_canonical_projected_merged_cubic.py canaries.json b5-canonical-reference.json \
    --pair full0/cubic-g00-w00000-00006.json selected0/cubic-g00-w00000-00006.json - \
    --pair full36/cubic-g36-w00000-00002.json selected36/cubic-g36-w00000-00002.json ledger/pair-support-g36.json \
    --pair full16/cubic-g16-w00000-00001.json selected16/cubic-g16-w00000-00001.json ledger/pair-support-g16.json
date -u +%FT%TZ > projection-canaries-finished.utc
