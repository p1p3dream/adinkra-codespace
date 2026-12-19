#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c four-bridge.sha256
sh check-five-face.sh
