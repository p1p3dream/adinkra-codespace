#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c decision.sha256
(cd ../minimal_tower; shasum -a 256 -c rank-audit.sha256 decision.sha256 inputs.sha256)
(cd ../gauge_rigidity; shasum -a 256 -c lift-audit.sha256 lift.sha256 audit.sha256 decision.sha256 inputs.sha256)
