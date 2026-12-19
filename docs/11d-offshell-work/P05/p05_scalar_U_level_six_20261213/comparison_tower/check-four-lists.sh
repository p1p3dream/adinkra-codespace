#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c four-lists.sha256
sh check-support-four.sh
