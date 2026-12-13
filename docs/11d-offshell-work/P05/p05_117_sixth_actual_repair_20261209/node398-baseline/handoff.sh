#!/bin/sh
set -eu
d=$1; dest=$2
until test -s "$d/gpu-final.sha256" && [ "$(wc -l <"$d/gpu-final.sha256"|tr -d ' ')" = 204 ];do
 if grep -q '^Partial GPU output' "$d/watch.log"; then cp -n "$d/watch.log" "$dest/gpu-incomplete.log";exit 2;fi
 sleep 90
done
jq -e '.complete and .cpu==204 and .gpu_exact_matches==204' "$d/gpu-final.json" >/dev/null
(cd "$d" && shasum -a 256 -c gpu-final.sha256 >/dev/null)
cp -n "$d/gpu-final.sha256" "$dest/gpu-final.sha256";cp -n "$d/gpu-final.json" "$dest/gpu-final.json"
python3 "$HOME/.claude/skills/comms/scripts/comms.py" send 01a012f0-3907-78d2-b7f6-c03e087daf49 "Node 398 GPU v2 is complete: 204/204 signed CPU receipts agree. This is an independent implementation control, not a new physical result. No rerun."
