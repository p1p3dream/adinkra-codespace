#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c old.sha256
sh verify.sh
(cd ../old_minimal; shasum -a 256 -c vertex.sha256 audit.sha256 decision.sha256 inputs.sha256)
