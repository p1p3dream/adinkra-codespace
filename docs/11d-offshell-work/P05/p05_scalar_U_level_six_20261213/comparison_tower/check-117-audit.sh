#!/bin/sh
# Recover the independent reviews' exact source bytes on stdout pipelines only.
set -eu
cd "$(dirname "$0")"
digest(){ shasum -a 256 | awk '{print $1}'; }
a=$(sed -e 's/a realization irreducible over rational T/an irreducible realization/' -e 's/ordinary component supergravity irreducible over rational T/ordinary strictly irreducible component supergravity/' ACTUAL117.md | digest)
b=$(sed 's/cannot be irreducible over rational T in this sense/cannot be irreducible in this sense/' INVISIBLE117.md | digest)
c=$(sed -e 's/Supplement to the scoped/Supplement to the unchanged/' -e 's/Here irreducible over rational T means/Here irreducible always means/' -e 's/quadratic polynomial is prime over rational T/quadratic polynomial is irreducible/' -e '46,47c\
and the shifts are 3,4,4. Thus the generators have coordinates
' ACTUAL117-CHECKS.md | digest)
test "$a" = a1f245b21ac049c3b0df3ea63644b424ed33c57ccd5c9ec1827484b61eaaa5f2
test "$b" = e1776768d4feb125896519ece3966bb4f9cbbe5a821ae6ef5c99173d913e63b5
test "$c" = 26446b05e82e0e9bdccc0555f1dbc57757c72b50059237a37a9a5368843ab4b4
grep -Fq "$a" review-actual117.md
grep -Fq "$b" review-invisible117.md
grep -Fq "$c" review-actual117-checks.md
grep -Fq "$(digest < TWO-KERNELS.md)" review-actual117-checks.md
grep -Fq "$(digest < GAUGE-JUMP.md)" review-gauge-jump.md
grep -Fq "$(digest < GLOBAL731.md)" review-global731.md
echo "Audited predecessor hashes reconstructed: $a $b $c"
