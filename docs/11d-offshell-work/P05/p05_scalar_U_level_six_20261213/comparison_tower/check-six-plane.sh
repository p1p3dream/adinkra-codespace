#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c six-plane.sha256
base=$(git rev-parse --show-toplevel)
here=$(pwd)
for key in forms43 mixed19; do
  (cd "six-local/$key"; shasum -a 256 -c decision.sha256)
  (cd "$base"; shasum -a 256 -c "$here/six-local/$key/inputs.sha256")
done
sh check-six-faces.sh
