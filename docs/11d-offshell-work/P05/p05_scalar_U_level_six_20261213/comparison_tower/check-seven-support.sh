#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c seven-support.sha256
base=$(git rev-parse --show-toplevel)
here=$(pwd)
(cd six-local/graph19; shasum -a 256 -c refinement.sha256)
(cd six-local/extra19; shasum -a 256 -c shared.sha256)
# The supplied input lists bind two temporary trees. Use only their local copies.
for key in graph19 extra19; do
  sed -e "s|  /private/tmp/p05-4544-19.Nj5tB43h/|  $here/six-local/mixed19/|" \
      -e "s|  /private/tmp/p05-19-last.jILzRv5W/|  $here/six-local/graph19/|" \
      "six-local/$key/inputs.sha256" | (cd "$base";shasum -a 256 -c -)
done
sh check-six-plane.sh
