#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c window1058.sha256
sh verify-adjacent.sh
