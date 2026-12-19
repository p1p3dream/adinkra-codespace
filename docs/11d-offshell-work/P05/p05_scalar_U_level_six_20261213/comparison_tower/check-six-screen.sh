#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c six-screen.sha256
sh check-five-corner.sh
