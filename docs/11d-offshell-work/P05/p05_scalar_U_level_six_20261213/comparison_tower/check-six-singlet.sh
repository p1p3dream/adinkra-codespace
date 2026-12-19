#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c six-singlet.sha256
here=$(pwd)
base=$(git rev-parse --show-toplevel)
(cd six-local/jet77; shasum -a 256 -c audit.sha256)
for a in test104 end77; do (cd six-local/$a; shasum -a 256 -c decision.sha256); done
(cd "$base"
 shasum -a 256 -c "$here/six-local/jet77/archive.sha256"
 shasum -a 256 -c "$here/six-local/test104/inputs.sha256"
 sed "s|  /private/tmp/p05-77-two-tops.GoEdfwSk/|  $here/six-local/jet77/|" "$here/six-local/end77/inputs.sha256" | shasum -a 256 -c -)
sh check-six-grid.sh
