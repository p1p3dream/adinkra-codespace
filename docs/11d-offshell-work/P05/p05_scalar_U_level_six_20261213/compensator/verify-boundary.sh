#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c boundary.sha256
sh verify-overlap.sh
