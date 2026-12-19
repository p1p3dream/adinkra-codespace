#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c scalars.sha256
(cd ../../p05_117_origin_ordinary_comparator_20261209 && shasum -a 256 -c SHA256SUMS)
sh ../verify-progress.sh
