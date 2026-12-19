# U1234-R5-L1: normalization correction and exact quadratic saturation

**Chart.** Choose the first adjugate response rows and their first cofactor units, the first deviation components \(z_L=-n_{L,3}\) and \(z_R=-n_{R,3}\), and the joined inverse. Take \(U=B_{1:4,:}\) (H-TN rows), the right projected correction in literal row 5, and the first left amplitude coordinate. All six normal coordinates vary. The \(k=u=0\) scale fibre is a different stratum.

## Literal normalization correction

The archived component routine divides the deviation vector \((-n_3,n_2)\) by its selected first entry, but does **not** divide the amplitude column extracted from the profile table. Consequently the historical lifted emitter had an asymmetric scale mismatch:

| Columns | Historical multiplier relative to the archived normalization |
|---|---|
| Both deviation columns | \(z_L z_R\) |
| Left amplitude direction | \(z_R\) |
| Right amplitude direction | \(z_L\) |

In the coefficient convention of that emitter, physical reciprocity would be \(z_R s^{\rm old}_L t_L=z_L s^{\rm old}_R t_R\), not its unweighted version. The corrected scale-free emitter multiplies **both** literal amplitude directions by \(z_L z_R\). The quadratic emitter instead uses the archived normalized deviations and neither amplitude multiplier. These two corrected forms differ only by the common unit on all four scale columns. The audit tests the normalized literal deviation matrices and the weighted reciprocity identity exactly.

The old amplitude-coupled solver traces are not tests of the physical rank-one saturation. The purely projected rows and fixed six-row rank test are unaffected by the common unit on the deviation columns. The old finite-cut exclusion used amplitude rows, so it is not asserted here absent a corrected or projection-only certificate.

## Exact degree and run status

For the corrected scale-free form all seven remaining projected rows have degree 5 and all three retained amplitude minors have degree 3 in its lifted ring. It has 76 generators in 70 variables, maximum degree 5 and 3,074 terms. The exact \(\mathbb Q(i)\) run reached degree-five Gröbner critical-pair processing without returning a basis.

The alternative exact incidence retains \(r\) and \(\omega\). It represents both inverses as matrix equations, normalizes deviations with \(z_i m_i=n_{i,2}\), and links independent graph, coefficient and correction entries to their literal matrix expressions. The last eight rows of \(B\) are represented by their eight independent scalars; the checker verifies the literal repeated pattern. The equations \(w=r\omega\) and \(v_L+r v_R=(w\Lambda_L,\omega\Lambda_R)\) preserve the same nonzero-product test. Each additional variable is uniquely determined on the units. The first-cofactor anchor is built from a quadratic Laplace circuit rather than an expanded cubic.

| Corrected presentation | Generators | Variables | Max degree | Terms |
|---|---:|---:|---:|---:|
| Scale-free | 76 | 70 | 5 | 3,074 |
| Quadratic, with \(r,\omega\) | 179 | 173 | 2 | 2,046 |

The quadratic input has 16 linear and 163 quadratic equations, with at most 35 terms in a generator. Inverse/unit equations encode saturation before either run. Even this input has not returned an exact basis: critical-pair fill now occurs at degree 3. The missing result is the saturated dimension or a candidate, not the chart construction. No target equations were added in the absence of a candidate, and no witness or boundary was replayed.

[Replay, quadratic and corrected 7+3 emitters](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic-20261202.json).
