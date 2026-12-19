#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c bridge.sha256
(cd ../.. && sh verify-current.sh)
