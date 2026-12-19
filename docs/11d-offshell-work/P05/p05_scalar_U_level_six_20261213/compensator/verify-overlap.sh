#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c overlap.sha256
sh verify-coupled.sh
