#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c six-lattice.sha256
sh check-six-screen.sh
