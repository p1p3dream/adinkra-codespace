#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c review-chain.sha256 top120.sha256
sh verify-free-wave.sh
