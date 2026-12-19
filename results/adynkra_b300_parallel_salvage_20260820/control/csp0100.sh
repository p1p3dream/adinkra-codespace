#!/bin/bash
set -euo pipefail
ROOT=/workspace/adynkra-b300-parallel
SRC=$ROOT/source
OUT=$ROOT/output/csp0100
mkdir -p "$OUT"
export PATH=/root/.cargo/bin:/usr/local/cuda-12.8/bin:$PATH
export CARGO_BUILD_JOBS=4
export ADINKRA_CSP_HEARTBEAT=10
cd "$SRC"
echo "{\"event\":\"m2_gate_start\",\"timestamp\":\"$(date -u +%FT%TZ)\"}"
nice -n 5 cargo test --release -p adinkra-codespace csp_m2_matches_v1_census -- --nocapture
echo "{\"event\":\"m2_gate_passed\",\"timestamp\":\"$(date -u +%FT%TZ)\"}"
/usr/bin/time -v nice -n 5 "$SRC/target/release/adinkra-codespace" cls-g-csp-shard L 3 100 200 4 "$OUT" 1
echo "{\"event\":\"csp_complete\",\"timestamp\":\"$(date -u +%FT%TZ)\"}"
