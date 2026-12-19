#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c ridge.sha256
sh check-eight-support.sh
