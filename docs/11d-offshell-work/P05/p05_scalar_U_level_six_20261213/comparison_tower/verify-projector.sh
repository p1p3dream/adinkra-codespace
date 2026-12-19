#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c projector.sha256
sh ../compensator/verify-origin117.sh
