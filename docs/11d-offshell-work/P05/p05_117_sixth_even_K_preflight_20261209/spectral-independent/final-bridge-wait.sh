#!/bin/sh
set -eu
cd "$(dirname "$0")"
while [ ! -s final-k6-normal1-bridged.json ]; do sleep 30; done
./target/release/seal_bridge watch-bridge.claim/typed.json watch-bridge.claim/audit.json final-k6-normal1-bridged.json >watch-bridge.claim/final.tmp
ln watch-bridge.claim/final.tmp final-k6-bridge.json
shasum -a 256 final-k6-bridge.json
cat final-k6-bridge.json
