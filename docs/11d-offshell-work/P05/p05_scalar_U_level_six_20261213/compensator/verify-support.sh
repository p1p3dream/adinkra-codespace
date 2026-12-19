#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c support.sha256
(cd ../first_slice && shasum -a 256 -c audit.sha256 decision.sha256 inputs.sha256)
(cd ../minimal_tower/edge641 && shasum -a 256 -c bridge.sha256 end770.sha256)
sh verify-review.sh
