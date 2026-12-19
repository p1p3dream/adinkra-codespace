#!/usr/bin/env bash
# Compact candidate worker. A separate verifier binds and ranks all outputs.
set -euo pipefail
if [[ $# != 5 ]]; then
    echo "usage: $0 ROOT PROJECTED PRUNING CANONICAL FULL" >&2
    exit 2
fi
r=$1 p=$2 prior=$3 canonical=$4 full=$5
cd "$r"
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
test -d "$maps"
sha256sum -c built.sha256
sha256sum -c "$p/late-bank.sha256"
jq -e '(.replays|length)==1 and .replays[0].group==36 and .replays[0].words==[0,483] and
       .replays[0].checked_algebraic_fields_identical' compact-resident-full-g36.json >/dev/null
jq -e '(.matched|length)==3 and all(.matched[];.rows_byte_identical)' "$prior/pruned-calibration-three-tranches.json" >/dev/null
mkdir -p compact-tail-candidate
export ADYNKRA_GPU_COMPACT_RESIDENT_LEADING=1 ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1 ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 ADYNKRA_GPU_CANONICAL_LEADING_PAIRS=0,1,20
exists() {
    local n=$1 base stat="$canonical/probe-output/jobs/p3-g$1-mp012/status.json"
    if [[ -f $stat ]] && jq -e '.event=="terminal" and .state=="succeeded"' "$stat" >/dev/null; then return 0; fi
    for base in compact-tail-candidate "$p/complete-rows" "$full/complete-rows"; do
        if compgen -G "$base/leading-g$n-w*.json" >/dev/null; then return 0; fi
    done
    return 1
}
active_projection() {
    python3 - "$1" <<'PY'
from pathlib import Path
import sys
want=[b"adynkra-11d-second-momentum-p3-gpu-leading-stream",sys.argv[1].encode()]
for f in Path("/proc").glob("*/cmdline"):
    try:
        argv=f.read_bytes().split(b"\0")
    except OSError:
        continue
    if argv[1:3]==want:
        raise SystemExit(0)
raise SystemExit(1)
PY
}
headroom() {
    [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge $1 ]]
}
launch_or_skip() {
    local n=$1 cap=$2 free=$3 out=$4
    echo "$(date -u +%FT%TZ) waiting for group $n budget=$cap"
    while true; do
        if exists "$n"; then return 13; fi
        if ! active_projection "$n" && headroom "$free"; then
            sleep 3
            if ! exists "$n" && ! active_projection "$n" && headroom "$free"; then break; fi
        fi
        sleep 8
    done
    echo "$(date -u +%FT%TZ) start compact group $n budget=$cap"
    if ! target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream "$n" "$maps" \
            "$out" all 0 "$cap" >"$out.log" 2>&1; then
        if grep -Eq 'persistent sparse workspace exceeds configured hard cap|insufficient CUDA memory for persistent sparse workspace' "$out.log"; then
            return 14
        fi
        tail -15 "$out.log"
        return 15
    fi
    local files
    files=("$out"/leading-g"$n"-w*.json)
    [[ ${#files[@]} = 1 ]] || return 15
    jq -e '.word_end_exclusive==.word_count_total and .compact_resident_leading_hook' "${files[0]}" >/dev/null || return 15
    ln "${files[0]%.json}.rows" compact-tail-candidate/ || return 15
    ln "${files[0]}" compact-tail-candidate/ || return 15
    echo "$(date -u +%FT%TZ) compact group $n candidate published"
}
if [[ ${FK_COMPACT_ADAPTIVE_RETRY:-0} == 1 ]]; then
    # The lowering cap excludes one GiB reserved for contraction/context.
    # Read the exact failed reserve and round its total budget upward.
    caps=()
    attempts=()
    pending=(32 33 34 35 41 37 39 40 42 43)
    fit_budget() {
        local f=$1 previous=$2 last need
        last=$(sed -nE 's/.*resident=([0-9]+) additional=([0-9]+) cap=([0-9]+).*/\1 \2/p' "$f" |tail -1)
        if [[ -n $last ]]; then
            read -r resident additional <<<"$last"
            need=$((resident+additional+1073741824))
        else
            need=$((previous+268435456))
        fi
        need=$(( (need+268435455)/268435456*268435456 ))
        if [[ $need -le $previous ]]; then need=$((previous+268435456)); fi
        printf '%s\n' "$need"
    }
    for n in "${pending[@]}"; do
        if exists "$n"; then continue; fi
        test -f "compact-low-g$n.log"
        caps[n]=$(fit_budget "compact-low-g$n.log" 2684354560)
        attempts[n]=0
    done
    while true; do
        best=0; budget=0; unfilled=0
        free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits)
        for n in "${pending[@]}"; do
            cap=${caps[n]:-0}
            if [[ $cap == 0 ]] || exists "$n"; then continue; fi
            unfilled=$((unfilled+1))
            if [[ $cap -le 8053063680 && $free -ge $((cap/1048576+1084)) ]] &&
               { [[ $best == 0 ]] || [[ $cap -lt $budget ]]; } && ! active_projection "$n"; then
                best=$n; budget=$cap
            fi
        done
        if [[ $unfilled == 0 ]]; then exit 0; fi
        if [[ $best == 0 ]]; then sleep 10; continue; fi
        attempts[best]=$((attempts[best]+1))
        out="compact-adaptive-g$best-r${attempts[best]}"
        if launch_or_skip "$best" "$budget" "$((budget/1048576+1084))" "$out"; then
            caps[best]=0
        else
            status=$?
            case $status in
              13) caps[best]=0;;
              14) caps[best]=$(fit_budget "$out.log" "$budget")
                  if [[ ${caps[best]} -gt 8053063680 ]]; then
                      echo "$(date -u +%FT%TZ) group $best needs more than compact budget ceiling"
                      caps[best]=0
                  fi;;
              *) exit 15;;
            esac
        fi
    done
fi
deferred=()
for n in 32 33 34 35 41 37 39 40 42 43; do
    if exists "$n"; then continue; fi
    if launch_or_skip "$n" 2684354560 3700 "compact-low-g$n"; then continue; else status=$?; fi
    case $status in
        13) ;;
        14) deferred+=("$n");;
        *) exit 15;;
    esac
done
for n in "${deferred[@]}"; do
    if exists "$n"; then continue; fi
    if launch_or_skip "$n" 4831838208 6600 "compact-medium-g$n"; then continue; else status=$?; fi
    if [[ $status == 13 ]]; then continue; fi
    if [[ $status != 14 ]]; then exit 15; fi
    if launch_or_skip "$n" 8053063680 10100 "compact-wide-g$n"; then continue; else status=$?; fi
    if [[ $status == 13 ]]; then continue; fi
    if [[ $status != 14 ]]; then exit 15; fi
    echo "$(date -u +%FT%TZ) all compact workspace caps insufficient for group $n"
done
