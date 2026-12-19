#!/bin/sh
set -eu
cd "$(dirname "$0")/minimal_tower/edge641"
for m in end770 spare window; do shasum -a 256 -c "$m.sha256"; done
sh verify-bridge.sh
