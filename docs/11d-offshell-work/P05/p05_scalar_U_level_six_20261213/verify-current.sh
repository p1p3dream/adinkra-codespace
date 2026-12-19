#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c current.sha256
sh verify-update.sh
(cd compensator && shasum -a 256 -c kernel.sha256)
