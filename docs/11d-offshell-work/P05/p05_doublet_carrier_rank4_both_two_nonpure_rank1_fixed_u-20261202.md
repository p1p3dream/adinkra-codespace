# Fixed first-four U: the actual rank-one saturation and measured blocker

> **Superseded amplitude-coupled traces:** the historical emitter in this note used separate left/right amplitude factors against a common deviation factor. See the [corrected literal chart](p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic-20261202.md). The projected rank equations are unaffected; do not use historical amplitude-coupled results as tests of physical reciprocity.

**Scope.** This time \(U=B_{1:4,:}\) is exactly the first-four H-TN block of d12c415b, not the alternative outer-normal pivot. All six normal coordinates vary. No H witness, axis or metric computation enters.

## Literal correction and proportionality

The unexpanded joined-graph inverse and bilinear profile presentation give the literal 12-row matrices \(B,D\) and amplitude directions \(\Lambda_L,\Lambda_R\) in the same middle basis, with the common correction/amplitude scale used previously. Write \(V=D_{1:4,:}\), \(W=B_{5:12,:}\), \(Z=D_{5:12,:}\). Introduce \(v_i\) by the unique solve \(U v_i=-V_i\) and write \(e_i=Z_i+W v_i\). Then the projected numerators of d12c415b are exactly \(\det(U)e_i\).

In the proportionality chart the rank-one requirement is
\[
e_R\ne 0,\qquad e_L+\rho e_R=0,\qquad
v_L+\rho v_R=\omega(\rho\Lambda_L,\Lambda_R),\qquad \rho\omega\ne0.
\]
There is no second fit for the common amplitude. In the determinant/inverse emitters, use \(u=v_L+\rho v_R\), so \(B u+D(1,\rho)^\top=0\), together with \(u=\omega(\rho\Lambda_L,\Lambda_R)\) and the separate right pivot solve. The split-block emitter instead solves both deviation columns independently in the first four rows; the formulas are equivalent by that block's invertibility.

The emitter accepts any one of the eight projected-right row units. The main computational probe uses literal row 5 and the first left amplitude coordinate. A separate full-cover presentation takes \(\eta\cdot e_R=1\) with eight selector variables. It retains every nonzero right correction and does not invert an amplitude coordinate, so the both-amplitude-zero fibre is not deleted. This presentation has an auxiliary affine-seven-space selector fibre. Computing the normal dimension would still require eliminating the scale variables or separating the possibly enlarged common-amplitude fibre. Projected rank zero is excluded by the selector, not by an unproven matrix-rank assumption.

## Measured elimination blocker

The literal determinant is degree eight with 1,225 terms. Its inverse-variable equation has degree nine. Replacing it by \(U U_{\mathrm{inv}}=I_4\) keeps the same localization and lowers the maximum degree to five.

| Form of the actual ideal | Generators | Variables | Max degree | Terms |
|---|---:|---:|---:|---:|
| Determinant unit, row 5 and first amplitude unit | 55 | 49 | 9 | 3,398 |
| Inverse block, same units | 70 | 64 | 5 | 3,008 |
| Separate deviation solves, same units | 55 | 49 | 9 | 3,530 |
| Full nonzero-right selector, inverse block | 69 | 70 | 5 | 3,423 |

Neither exact run returned a basis. Both the determinant-unit and inverse-block versions reached degree-five pair processing. The fixed-pivot split-prime diagnostic reached 10,000-row batches with 100,559/115,557 and 111,686/128,879 monomial counts. The separate deviation solves reduced the first such batch to 85,293/102,996 monomials, but still reached another 10,000-row batch without a basis. These are solver traces, not dimension or emptiness tests. The outstanding obstacle is the Gröbner elimination of the already localized, coupled correction/amplitude ideal on the actual fixed U chart.

[Replay and exact full-chart emitters](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_fixed_u.py) · [Input receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_fixed_u-20261202.json).
