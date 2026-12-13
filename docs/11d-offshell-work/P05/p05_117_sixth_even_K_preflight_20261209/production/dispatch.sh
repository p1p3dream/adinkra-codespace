#!/bin/sh
set -eu
cd "$(dirname "$0")"
id=$1
rt=$2
if [ -f admit-node-ids ] && ! grep -qx "$id" admit-node-ids; then printf "held %s %s\n" "$id" "$rt"; exit 0; fi
p=$(cat repo)
d=nodes/$id/$rt
case "$id:$rt" in *[!0123456789:]*) exit 2;; esac
test "$id" -lt 216; test "$rt" -lt 5
test ! -f "$d/finish.json" || exit 0
mkdir "claims/$id-$rt" || exit 3
trap 'rmdir "claims/$id-$rt"' EXIT
mkdir -p "$d"
test ! -f "$d/finish.json" || exit 0
test "$(shasum -a 256 prior-e0-k6.json | awk '{print $1}')" = 05b7fa0c2b44f068875519170640d12cd54930a57f50cf19585d36c521d7a4f4
test "$(shasum -a 256 prior-node124.json | awk '{print $1}')" = cf55790c1a135023a2b27c4d6d03be36dcca8d7daec3be3dda89d9156f6d4f61
tmp="$d/.finish.$$"
./target/release/prod "$p/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin" /private/tmp/p05-117-highest.dICxVc/D_eta-single117-equation.json.gz "$p/docs/11d-offshell-work/P05/p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json" decic216.tsv "$id" "$rt" "$d" >"$tmp" 2>"logs/$id-$rt.$$.log"
jq -e --argjson id "$id" --argjson rt "$rt" '.node==$id and .rt==$rt and .receipts>0' "$tmp" >/dev/null
ln "$tmp" "$d/finish.json"
