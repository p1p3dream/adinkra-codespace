#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ -s p0-weyl/pilots.json && -s p0-pilot/finished_utc ]]
mkdir -p p0-full
cp -n p0-pilot/exact-source-column-* p0-full/
sha256sum target/release/adinkra-codespace p0-weyl/weyl ordinary-p0-schedule.json p0-weyl/route.txt >p0-full/pins.sha256
date -u +%FT%TZ >p0-full/production_started_utc
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_FK_B5_10001_CORRECTED=1
target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-p0-capture 3-9,14-43 \
    "$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824" p0-full ordinary-p0-schedule.json 0 10737418240
date -u +%FT%TZ >p0-full/finished_utc
