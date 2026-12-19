#!/bin/sh
# Read only. Verify new and upstream receipts without starting a solver.
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c sparse.sha256
sh check-deletion.sh
