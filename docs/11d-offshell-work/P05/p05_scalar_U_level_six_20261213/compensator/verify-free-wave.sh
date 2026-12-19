#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c free-wave.sha256 singlet.sha256 axes.sha256 slice.sha256 layer.sha256 parity.sha256
(cd ../minimal_tower/edge641 && shasum -a 256 -c two-signs.sha256)
sh verify-control.sh
