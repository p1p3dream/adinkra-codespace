#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adynkra-runs/primal-p3-preflight.rvmCoJ"
bin=target/release/adinkra-codespace
maps="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
export LC_ALL=C
echo "profile=$(sha256sum "$bin" | cut -d' ' -f1) started=$(date -u +%FT%TZ)"
"$bin" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 0 "$maps" replay-output 0 17179869184 > replay.log 2>&1
for k in 0 1 2; do cmp "replay-output/columns/p3-c0-p$k.adfxp3" "probe-output/columns/p3-c0-p$k.adfxp3"; done
cmp <(jq -c '[.primes[].p2_rows]' replay-output/jobs/p3-g0-mp012/checkpoint.json) \
    <(jq -c '[.primes[].p2_rows]' probe-output/jobs/p3-g0-mp012/checkpoint.json)
echo "independent replay matched all three p3 artifacts and all three embedded p2 blocks"
"$bin" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 1-43 "$maps" probe-output 0 21474836480 > production.log 2>&1
echo "corrected group run completed $(date -u +%FT%TZ)"
