#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c control4.sha256
(cd ../../p05_117_transverse_restriction_20261212/regular/controls4 && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256)
sh verify-scalar.sh
