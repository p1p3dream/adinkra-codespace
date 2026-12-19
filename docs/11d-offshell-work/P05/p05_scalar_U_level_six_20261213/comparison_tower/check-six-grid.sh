#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c six-grid.sha256
sh check-six-lattice.sh
