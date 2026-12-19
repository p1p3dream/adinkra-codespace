#!/bin/sh
set -eu
d=$(dirname "$0"); remote=/tmp/p05-rolling-gpu-exact-v2-20261210
while :; do
 if rsync -a -c "stonkbot:$remote/nodes/398/2/n*.json" "$d/gpu/"; then
 "$d/check/target/release/p05-second-scalar-exact" "$d" >"$d/.progress"
 mv "$d/.progress" "$d/progress.json"
 if jq -e .complete "$d/progress.json" >/dev/null; then
 cp "$d/progress.json" "$d/gpu-final.json"; (cd "$d" && shasum -a 256 gpu/n*.json >gpu-final.sha256); exit 0
 fi
 if ssh -o BatchMode=yes stonkbot "test ! -d /proc/306295 && ! pgrep -x rolling_gpu >/dev/null";then echo 'Partial GPU output after worker exit. No retry.'; exit 2;fi
 fi
 sleep 90
done
