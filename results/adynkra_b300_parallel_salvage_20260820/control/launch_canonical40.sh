#!/bin/bash
set -euo pipefail
ROOT=/workspace/adynkra-b300-parallel
BIN=$ROOT/control/adinkra-codespace-itemspec-7d9d9d1
OUT=$ROOT/output/cls_g_csp_shards_L_3blocks_canonical_b300
mkdir -p "$OUT"
export ADINKRA_CSP_HEARTBEAT=15
export ADINKRA_CSP_POD=b300
exec nice -n 10 "$BIN" cls-g-csp-shard-items L 3 "105,109,111-112,127,130,132,135-136,138,141-142,145,149,164,172,177,179,183,195,198,202,207,213,219,232,236,242,250,254,275,285,288,290,295-296,315,340,361,365" 24 "$OUT"
