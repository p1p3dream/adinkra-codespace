#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c top-five.sha256
sh check-top-four.sh
shasum -a 256 -c two-branch.sha256
