#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c adjacent.sha256
sh verify-boundary.sh
(cd ../comparison_tower; sh verify-factor.sh)
