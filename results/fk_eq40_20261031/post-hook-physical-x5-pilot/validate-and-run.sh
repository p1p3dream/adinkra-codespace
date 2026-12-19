#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
pilot=$(cat pilot-scaled.pid)
while stat=$(ps -p "$pilot" -o stat=) && [[ "$stat" != Z* ]]; do sleep 5; done
base=../primal-p3-preflight.rvmCoJ/probe-output
rank=../primal-cubic-stream.vXsow4/fk-hook-rank
python3 check_physical_x5_stream_pilot.py pilot finer-batch "$base/jobs" > pilot-receipt.json.tmp
mv pilot-receipt.json.tmp pilot-receipt.json
sha256sum pilot-receipt.json
mkdir -p pilot-rank
for prime in 1073741783 1073741723 1073741719; do
  mm="pilot-rank/p$prime"
  python3 export_primal_cubic_rank_rows.py "$base/p3-production-manifest.json" "$prime" "$mm.matrix" \
    pilot/cubic --leading-roots pilot/leading --physical-x5 --subset 0,1,2 > "$mm-export.json"
  "$rank" "$mm.matrix" "$mm.minor" > "$mm-rank.txt"
  if [[ $(head -n 1 "$mm-rank.txt" | awk '{print $4}') != 0 ]]; then
    python3 verify_hook_gaussian_minor.py "$mm.matrix" "$mm.minor" > "$mm-minor.json"
  fi
  cat "$mm-rank.txt"
done
if ! awk 'FNR==1 && $4 != 0 {found=1} END{exit !found}' pilot-rank/*-rank.txt; then
  echo "three-column pilot was zero in all fields; full run not started"
  exit 0
fi
available=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -n1 | tr -d '[:space:]')
[[ "$available" =~ ^[0-9]+$ && "$available" -ge 12288 ]] || { echo "not enough free device memory"; exit 1; }
echo "validated physical X5 covector; production groups 3-43"
maps="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
exec target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-physical-x5-stream 3-43 "$maps" production all 0 10737418240
