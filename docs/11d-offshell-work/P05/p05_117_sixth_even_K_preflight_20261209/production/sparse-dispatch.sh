#!/bin/sh
set -eu
cd "$(dirname "$0")"
id=$1
rt=$2
: "${SPARSE_ROSTER:?}" "${SPARSE_ROSTER_SHA:?}"
p=$(cat repo)
d=nodes/$id/$rt
case "$id:$rt" in *[!0123456789:]*) exit 2;; esac
test "$rt" -lt 5
test ! -f "$d/sparse-finish-$SPARSE_ROSTER_SHA.json" || exit 0
if ! mkdir "claims/$id-$rt"; then printf 'active %s %s\n' "$id" "$rt"; exit 0; fi
trap 'rmdir "claims/$id-$rt"' EXIT
mkdir -p "$d"
test ! -f "$d/sparse-finish-$SPARSE_ROSTER_SHA.json" || exit 0
test "$(shasum -a 256 prior-e0-k6.json | awk '{print $1}')" = 05b7fa0c2b44f068875519170640d12cd54930a57f50cf19585d36c521d7a4f4
test "$(shasum -a 256 prior-node124.json | awk '{print $1}')" = cf55790c1a135023a2b27c4d6d03be36dcca8d7daec3be3dda89d9156f6d4f61
tmp="$d/.sparse-finish.$$"
path_pack="$p/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
path_det="$p/docs/11d-offshell-work/P05/p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json"
./target/release/sparse "$path_pack" - "$path_det" decic216.tsv "$id" "$rt" "$d" "$SPARSE_ROSTER" "$SPARSE_ROSTER_SHA" >"$d/.plan.$$"
plan="$d/plan-$SPARSE_ROSTER_SHA.json"
if [ -f "$plan" ]; then cmp "$plan" "$d/.plan.$$"; else ln "$d/.plan.$$" "$plan"; fi
./target/release/sparse "$path_pack" /private/tmp/p05-117-highest.dICxVc/D_eta-single117-equation.json.gz "$path_det" decic216.tsv "$id" "$rt" "$d" "$SPARSE_ROSTER" "$SPARSE_ROSTER_SHA" >"$tmp" 2>"logs/sparse-$id-$rt.$$.log"
jq -e --argjson id "$id" --argjson rt "$rt" '.node==$id and .rt==$rt and .receipts>0' "$tmp" >/dev/null
ln "$tmp" "$d/sparse-finish-$SPARSE_ROSTER_SHA.json"
