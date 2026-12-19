#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c factor.sha256
sh verify-old.sh
