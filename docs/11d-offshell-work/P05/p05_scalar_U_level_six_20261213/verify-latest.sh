#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c latest.sha256
sh verify-all.sh
(cd comparison && shasum -a 256 -c cross.sha256)
(cd minimal_tower/edge641 && shasum -a 256 -c two-signs.sha256)
