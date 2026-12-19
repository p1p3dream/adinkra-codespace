# Visibility and the single 120: audit index

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

All paths relative to
`docs/11d-offshell-work/P05/p05_scalar_U_level_six_20261213/comparison_tower/`.
The originals are unchanged; read the refinements as separate notes.

| Hand audit input | SHA-256 |
|---|---|
| [WAVE120.md](WAVE120.md) | b0c7e3aabc6739b333054cc165d1975cb474b3bc5b0a9d39d4ea3b96aff599aa |
| [COST120.md](COST120.md) | 18cab1e1076a169f4894fa84b8820a5ae029ad76263f3b609c783f3b2a2d8210 |
| [INTRINSIC98.md](INTRINSIC98.md) | 333db90bf0f7ee049ac7b9d14f986aad21204ab1331b1c48bcdc6b95361571c0 |
| [STRICT-VISIBLE.md](STRICT-VISIBLE.md) | 1473deaafdd8db7a8a306a382fa963d890a0a3e564ba23533570bdd23e334c05 |
| [EXACT120.md](EXACT120.md) | fd761434342a3f9dcb029bf6eb487c9f633e428b6a70bd91a7239ded3c1b1be6 |

## A. Contract

The strengthened regular-visibility test is incompatible with the
saturated criterion over rational T. The weaker condition that only
solutions be observable does not say that all non-solutions are
detected. The additional solution-limit obstruction in STRICT-VISIBLE
has its own hypothesis, not deduced from absence of vertex torsion.
The 120 construction does not meet the strengthened test.

## B. Review and corrections

Sol session 01a012f0-3907-78d2-b7f6-c03e087daf49. Turn
01a27580-eed0-79c2-a0cd-9bc5b8c80950 checked rational multiplicity
one assuming the ordinary rational graded active modules. An initial
slice argument already excluded equality in the two COST120 bounds.
Turn 01a27585-5209-7a51-afc2-f01de0d91038 passed STRICT-VISIBLE and
the exact character certificates with one required textual correction:
height clipping preserves parity. The reviewed text of EXACT120
had SHA-256 377df9c8312144bb220e06d54d2df557205d5f199faa14f6fb33b9fe98854140.
The version above implements the requested caps 10 and 9; the
checked grid already covered both. No certificate number changed.
The hand reviews were not independent executions of the readers.

## C. Reproduction and cross-check

Run `shasum -a 256 -c visible120.sha256` here. For a fresh replay:

    out=$(mktemp -d)
    rustc --edition 2021 -C overflow-checks=on -O char120_exact.rs -o "$out/main"
    rustc --edition 2021 -C overflow-checks=on -O char120_cross.rs -o "$out/cross"
    "$out/main" | diff -u char120_exact.final -
    "$out/cross" | diff -u char120_cross.log -

The second route uses the opposite half-spinor, exterior multiplication
by successively adjoining each weight, and the alternating square via
the tensor-square minus diagonal trace divided by two. It extracts
D5 multiplicities by multiplying by negative-root differences.
Pruning a negative initial coordinate sum is safe because subtracting
positive D5 roots cannot increase any such prefix sum. The integral
Weyl product replaces the first reader's dimension recursion. The
direct triangular cover constructs the same jump cost without using
the inverse. It shares the numerical visibility certificate (four
tables embedded in the first source), but checks its two sides on
the independently generated character and grid. The first reader
alone checks the jump dual and incompatibility of simultaneous equality.
Development transcripts in char120-development are not certificates.

The checks give m=1 by the rational argument and the 120 occurrence,
rank 7864320, 81 grouped D5 types and 924 tested columns. Minimum
jump 302852 and minimum invisible count 1416986 are attained
**separately as character data**, not certified as lattice counts.
The new direct check is small and does not use a new physical probe.
