#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c three-face.sha256
sh check-form-tops.sh
