#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c form-tops.sha256
sh check-top-five.sh
