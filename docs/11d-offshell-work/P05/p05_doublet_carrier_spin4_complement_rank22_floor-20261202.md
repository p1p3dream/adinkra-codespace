# P05: Fixed \((2,2)\) rank floor and transfer to nonzero high blocks

The branch with all five specified high and forbidden blocks zero is excluded for the fixed pure-time return family. In the actual \((2,2)\) multiplicity space, a **48-dimensional principal restriction is fixed**, has exact rank **38** and inertia **\((24,14,10)\)**. Any candidate complement has only **19** copies of this isotype. The receipt includes a nonzero exact \(38\times38\) principal determinant with its row and column indices.

Two further branches are also excluded: if only \((2,4)\) is allowed nonzero, or only \((4,2)\) is allowed nonzero, a different fixed literal minor has rank **24**. These two exclusions permit arbitrarily large rank or norm in the one allowed high block. The full nonzero-cap problem remains open.

## Why the principal form is fixed

Remove the four scalar form copies and keep \(U'=4v+2t_++2t_-\). The full invariant alternating-four parameter count on \(U'\times U'\) is:

| Form-pair channels | Count |
| --- | ---: |
| Vector to vector | 288 |
| Same chirality two-form to two-form | 112 |
| Opposite chirality two-form to two-form | 8 |
| Vector to two-form, both orders | 256 |
| **Total** | **664** |

The checker enumerates these channels independently from the actual exterior-four character and both form multiplicities, and matches the complete ordered column list to the earlier \(696\times664\) map. Its rank is 664, so fixing the five projected blocks fixes every coefficient on \(U'\times U'\). Scalar-form parameters and all terms with a \(Q\otimes L\) endpoint cannot affect this principal restriction.

The adapted highest-weight basis is verified literally against the archived basis. It removes 16 copies from the scalar form inputs and four from \(Q\otimes L\), leaving 48 of the original 68. Deletion alone gives the softer lower bound \(62-2(20)=22\); the literal rank is 38.

## Exact transfer beyond the joint-zero branch

Let \(H_{24},H_{42},H_{33}\) denote the three nonzero high blocks in the pinned factored charts. Their vectorized entries, together with the forbidden entries fixed to zero, form a 696-coordinate vector \(h\). Choose the archived independent 664 rows \(I\) of the high map \(M\). The resulting principal form is exactly
\[
 S(h)=S_0+\operatorname{unvec}_{48}\!\bigl(\Phi h_I\bigr),
 \qquad \Phi = M_{\rm low}(M_I)^{-1}.
\]
The receipt gives the sparse \(2304\times664\) transfer. The checker constructs \(M_{\rm low}\) using the complete form-weight Clebsch data, verifies \(\Phi M_I=M_{\rm low}\), and checks 4,608 cells on two independent saved literal corrections.

The transfer yields these exact fixed-minor certificates. The rank in the table is a certified lower bound from a literal submatrix, not an optimized rank search.

| High blocks allowed nonzero | Fixed minor rank |
| --- | ---: |
| None | 38 |
| \((2,4)\) only | 24 |
| \((4,2)\) only | 24 |
| \((3,3)\) only | 12 |
| Both chiral blocks | 16 |
| \((2,4)\) and \((3,3)\) | 12 |
| \((4,2)\) and \((3,3)\) | 12 |
| All three | 4 |

A second, rank-cap-aware certificate gives a necessary magnitude inequality. On the selected nonsingular principal 38-space let \(Y_0\) be the fixed form, \(\rho\) the exact row-norm upper bound for \(\|Y_0^{-1}\|_2\), and \(\beta_i^2\) the sum of squared Gaussian moduli of the restricted transfer coefficients for block \(i\). If the final rank is at most 19, its restriction to this 38-space has at least 19 orthonormal null vectors. The correction maps each such vector to minus \(Y_0\) on that vector. Thus its squared Frobenius norm is at least \(19/\rho^2\). For actual rank caps \(r=(4,4,7-c)\), Cauchy and the bounds \(\|H_i\|_F^2\le r_i\|H_i\|_2^2\) then give
\[
 \sum_i\|H_i\|_2^2\ \ge\
 \frac{19}{\rho^2\sum_i r_i\beta_i^2}.
\]
The constants are exact rationals in the transfer receipt. This rules out a sufficiently small nonzero neighborhood for each actual rank-cap family. It is **not** a rank-only exclusion of the allowed high blocks at arbitrary magnitude. No joint low-rank witness for that remaining case, global nonlinear fit, or tilt is claimed.

[Floor checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_rank22_floor.py) · [Transfer checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_rank22_transfer.py) · [Floor receipt](p05_doublet_carrier_spin4_complement_rank22_floor-20261202.json) · [Exact matrix and transfer](p05_doublet_carrier_spin4_complement_rank22_floor_matrix-20261202.json) · [Nonzero-branch receipt](p05_doublet_carrier_spin4_complement_rank22_floor_transfer-20261202.json).
