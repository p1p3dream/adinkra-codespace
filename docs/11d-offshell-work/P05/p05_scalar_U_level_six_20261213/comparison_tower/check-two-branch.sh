#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c two-branch.sha256
sh check-four-lists.sh
