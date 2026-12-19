#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c weight-three.sha256
grep -Fx 'exact dimensions [769020, 69212]' w3_join.log
grep -Fx 'upper 12' w3_symbol.log
grep -Fx 'upper 13' w3_high_symbol.log
grep -Fx 'integral substitution passed; dual sign and deletion rejected' w3_horizontal.log
grep -F 'modular projection 1.' w3_jet_control.log
