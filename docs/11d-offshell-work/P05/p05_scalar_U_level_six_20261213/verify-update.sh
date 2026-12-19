#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c update.sha256
sh verify-latest.sh
(cd compensator && shasum -a 256 -c control.sha256)
