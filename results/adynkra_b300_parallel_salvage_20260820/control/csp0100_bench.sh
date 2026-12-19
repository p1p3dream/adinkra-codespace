#!/bin/bash
set -euo pipefail
ROOT=/workspace/adynkra-b300-parallel
SRC=$ROOT/source
OUT=$ROOT/output/csp0100
export ADINKRA_CSP_HEARTBEAT=10
cd "$SRC"
START=$(date +%s)
nice -n 10 "$SRC/target/release/adinkra-codespace" cls-g-csp-shard L 3 100 200 4 "$OUT" 1
END=$(date +%s)
echo "{\"event\":\"csp_complete\",\"wall_seconds\":$((END-START)),\"timestamp\":\"$(date -u +%FT%TZ)\"}"
