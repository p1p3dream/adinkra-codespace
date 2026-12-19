#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c five-corner.sha256
sh check-four-bridge.sh
