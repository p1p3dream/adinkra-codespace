#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c origin117.sha256
sh verify-higher.sh
