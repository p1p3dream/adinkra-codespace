#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c five-face.sha256
sh check-three-face.sh
