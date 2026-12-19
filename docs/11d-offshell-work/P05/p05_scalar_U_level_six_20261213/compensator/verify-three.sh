#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c three.sha256
sh verify-support.sh
