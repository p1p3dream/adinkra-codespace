# Exact vector+cubic+hook lift on the frozen 64 rows

**One genuine traceless hook copy restores exact membership.** On the sealed 64-row panel, adjoining `75111;0,0` (doubled highest weight) gives coefficient and augmented ranks **13 and 13**. A single shared coefficient vector matches all 64 source values. The vector+cubic obstruction remains valid without the hook.

## Physical polarization and copy normalization

Use $V\otimes\Lambda^2V$ with the last two slots ordered and antisymmetric. In the Cartesian metric `diag(-1,1,...,1)`, let $k=(1,-1,0^9)$ and $\ell=(-1,-1,0^9)$, so $k\cdot\ell=2$. Take
\[
P=5 k\otimes(k\wedge\ell)+\sum_{i,j}g^{ij}e_i\otimes(e_j\wedge k).
\]
The last-pair antisymmetry is literal. Both terms vanish under three-slot alternation. Under $c(v\otimes(u\wedge w))=(v\cdot u)w-(v\cdot w)u$, their contractions are $-10k$ and $10k$, respectively; the other mixed contraction follows by antisymmetry. Thus this is a nonzero traceless Young hook. The exact Cartesian checker verifies all 36 transverse rotation generators and weight $+2$ for the normalized boost sending $e_0\mapsto-2e_1$ and $e_1\mapsto-2e_0$. The packed evaluation argument uses the sealed Cartan convention, where it has weight $-2$; the exact Young, trace and compact identities were checked again there. The receipt binds the packed numerator and denominator 8.

For each attempted copy, the right highest vector is cut by all spinor traces, the hook alternation and trace maps, and the five raising operators. The exact right Gram uses the two-form ordering signs in the Weyl dual. The exterior-nine contraction uses the established degree-nine exact native transpose, with an independent depth-one control. Shared right packets use exactly the same transported covectors, not merely equal weights.

## Quotient and full membership

Start with `33333;0,0`. Its full column is nonzero but its entire quotient modulo the sealed rank-12 image is zero, including the saved dual read. Fourteen complete hook copies have zero full quotient. The fifteenth, `75111;0,0`, has normalized left and right highest denominators 6 and 1. It pairs to `6500352/1111` with the old dual. Its coefficient in the joined solution is `4861/508723200`, contributing exactly `111803/1999800` to that dual. The full quotient and common-parameter solve, not this single pairing, certify the lift.

The joined coefficient order is the sealed 23 vector+cubic coordinates followed by the 15 hook copy IDs in receipt order. Only the last hook coefficient is used. The independent arithmetic audit reconstructs the 13-minor, verifies each 64-coordinate quotient and substitutes one vector into all 64 equations with zero residual. The coefficient minor on zero-based rows `(0,4,12,18,19,23,31,41,45,46,59,60,63)` is
```text
-2465821282845868618776000904525084643658657587923785082847702810624 i
/ 837821012047290802001953125
```

The positive certificate stops the search. Thirty-two hook copy pairs were not completely read and no complete projected hook rank is claimed. An exact common fit on these 64 frozen rows, ending at manifest 24, does not decide any other source row. No source, orbit, or old top computation was rerun and no cap was raised.

[Exact receipt](p05_full32_metric_d9_hook_fixed64-20261203.json) · [Arithmetic audit](p05_full32_metric_d9_hook_fixed64-20261203-audit.json) · [Selected native inputs and highest constraints](p05_full32_metric_d9_hook_fixed64-20261203-input.tgz) · [Checker](../../../scripts/offshell11/p05_full32_metric_d9_hook_read.py).
