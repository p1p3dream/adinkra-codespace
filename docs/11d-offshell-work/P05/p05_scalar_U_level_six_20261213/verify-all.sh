#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c all.sha256
sh verify-only.sh
(cd minimal_tower/edge641 && shasum -a 256 -c review.sha256 descent.sha256)
