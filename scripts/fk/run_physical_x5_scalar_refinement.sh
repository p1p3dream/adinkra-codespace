#!/usr/bin/env bash
# Run only the exact post-cubic support of the frozen scalar-gauge test.
set -euo pipefail
if [[ $# != 6 ]]; then
    echo "usage: $0 BIN MAPS CUBIC_FOLLOWUP VERIFIED_PILOT PINNED_INPUTS RUN_DIR" >&2
    exit 2
fi
bin=$(realpath "$1")
maps=$(realpath "$2")
followup=$(realpath "$3")
pilot=$(realpath "$4")
pins=$(realpath "$5")
run=$(realpath "$6")
atlas="$run/atlas"
code=$(cd "$(dirname "$0")" && pwd)
export PATH=/usr/local/cuda/bin:$HOME/.cargo/bin:$PATH
export LC_ALL=C
test -x "$bin"
test -d "$maps"
test -f "$pilot"
want=$(awk -v p="$bin" '$2==p { print $1 }' "$pins")
test -n "$want"
test "$(sha256sum "$bin" | cut -d' ' -f1)" = "$want"
# The last two expected groups are the entire outstanding cubic support.
# A ready filename is not treated as evidence until the raw-shard verifier
# checks its range, source identity and every byte.
shopt -s nullglob
for g in 27 30; do
    while :; do
        have=( "$followup/g$g/cubic/"*.json )
        if (( ${#have[@]} > 0 )); then break; fi
        pid=$(cat "$followup/deep.pid")
        state=$(ps -p "$pid" -o stat=)
        if [[ -z $state || $state == Z* ]] || ! grep -azq 'deep.sh' "/proc/$pid/cmdline"; then
            echo "Cubic followup handle is not live and group $g has no published report" >&2
            exit 4
        fi
        sleep 12
    done
done
extra=( "$followup"/g*/cubic/*.json )
base_args=( "$atlas" --scalar-focus --transverse-scalar "$atlas/source-scalar-preserving-gauge-composition-20261119.json"
            --extra-cubic "${extra[@]}" )
python3 -u "$code/audit_physical_x5_gauge_channels.py" "${base_args[0]}" "$run/base-rank.json" "${base_args[@]:1}"
python3 -u "$code/select_physical_x5_refinement_support.py" "$run/base-rank.json" \
    "$atlas/p3-production-manifest.json" "$run/support.json"
status=$(jq -r .status "$run/support.json")
if [[ $status == rank-77-no-refinement ]]; then
    date -u +%FT%TZ > "$run/finished_utc"
    exit 0
fi
test "$status" = refine
groups=$(jq -r '.groups | join(",")' "$run/support.json")
export ADYNKRA_FK_X5_SUPPORT_COLUMNS=$(jq -r '.columns | join(",")' "$run/support.json")
test -n "$groups"
test -n "$ADYNKRA_FK_X5_SUPPORT_COLUMNS"
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2
export ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1
export ADYNKRA_FK_X5_GAUGE_REFINEMENT=1
unset ADYNKRA_FK_X5_TRANSVERSE_VECTOR
while [ "$(nvidia-smi -i 0 --query-gpu=memory.free --format=csv,noheader,nounits)" -lt 14000 ]; do sleep 12; done
date -u +%FT%TZ > "$run/refinement_started_utc"
# Single plan upload and PBW traversal per retained lane, shared by all
# seven contraction bands. No fallback to expanding keys on the host.
nice -n 12 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-all-weyl-stream \
    "$groups" "$maps" "$run/refinement" all 0 12884901888 >"$run/refinement.log" 2>&1
outputs=( "$run/refinement/"*/*/*.json )
python3 -u "$code/audit_physical_x5_gauge_channels.py" "${base_args[0]}" "$run/refined-rank.json" \
    "${base_args[@]:1}" --refinement-pilot "$pilot" --refinement "${outputs[@]}"
date -u +%FT%TZ > "$run/finished_utc"
