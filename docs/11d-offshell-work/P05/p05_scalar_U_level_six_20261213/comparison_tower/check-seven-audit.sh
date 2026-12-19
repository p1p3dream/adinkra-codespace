#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c seven-audit.sha256
base=$(git rev-parse --show-toplevel)
here=$(pwd)
(cd six-local/shared175
 shasum -a 256 -c SEAL.sha256
 shasum -a 256 -c COPIED.sha256
 cmp pure_recompute.log ../graph19/five_mix2_cert.log
 cmp coupled_recompute.log ../extra19/certificate.log
 grep -E '^Tprime mask (00011|00101|00110),' ../graph19/five_jet.log | cmp - top_recompute.log
 sed "s|  /private/tmp/p05-4544-19.Nj5tB43h/|  $here/six-local/mixed19/|" ARCHIVE.sha256 | (cd "$base";shasum -a 256 -c -))
sh check-seven-support.sh
