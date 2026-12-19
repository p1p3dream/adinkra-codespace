# P05: The certified PSD detector witness does not extend at zero invisible coordinates

The PSD detector root is valid. However, **both complete tensor multiplicity blocks have rank at least ten** for this root with its four invisible \(H_{33}\) coordinates fixed to zero, regardless of the allowed chiral and other homogeneous coefficients. The cap is nine. The failure is already present in one fixed exterior nonscalar cross column of each detector. This is a point-and-extension obstruction, not an exclusion of other roots, reassigned invisible coordinates, or the \(c=0\) roster.

## Audit of the exact PSD certificate

The exact rational box verifier replays. A separate direct complex-matrix computation at its rational center matches all 36 residual coordinates and all 2,160 derivatives with respect to the 60 real input coordinates. This checks the \(A,B,C,A\) embedding, real/imaginary ordering, signed partner convention, and the \(zz^\dagger\) contribution. Exact box bounds also certify full column rank of \(U\) and \(z\ne0\). Thus the rank-nine detector and its positive rank-one core are not in question.

## Linear cross test

Let \(D\) denote a rank-nine \(14\times14\) detector and \(J\) the certified nine-coordinate principal chart. Write \(K\) for its other five detector coordinates. For any exterior or additional cross column \(Y\), a rank-nine completion requires
\[
 Y_K-D_{KJ}D_{JJ}^{-1}Y_J=0 .
\]
The detector chart depends only on the fixed \(H_{33}\), so the equations are linear in any free chiral and other homogeneous coordinates of \(Y\). This includes the two previously identified fixed spectator partial traces of the chiral blocks and the vanishing forbidden blocks.

In each tensor isotype, one selected cross column is already independent of **all** of these free variables. The sealed affine transfer shows exactly zero \(H_{24}\) and \(H_{42}\) coefficients on that column's detector rows. Both endpoints are in the nonscalar exterior sector; parameters with a scalar or \(Q\otimes L\) endpoint cannot contribute. Thus even dropping the fixed partial-trace equations cannot change this residual.

| Tensor isotype | Nine chart indices | Extra detector row | Fixed external column |
| --- | --- | ---: | ---: |
| \((1,3)\) | \(14,15,16,20,21,23,24,26,27\) | 25 | 29 |
| \((3,1)\) | \(14,15,16,17,18,21,22,24,25\) | 23 | 27 |

Indices refer to the zero-based adapted 30-dimensional nonscalar exterior chart. The checker validates both nine-square charts by rational interval bounds. In each case it then appends the indicated extra row and fixed external column. The \(10\times10\) center minor has an exact nonzero determinant. On the certified radius-\(10^{-20}\) coordinate box, its rational bound on
\(\|M_{\rm center}^{-1}\|_\infty\|\Delta M\|_\infty\) is less than \(3.86\times10^{-18}\). The bound follows directly from the quadratic \(H_{33}=UU^\dagger\) entry errors and the literal linear transfer coefficients. Hence the appended minor is nonsingular at the exact algebraic root, forcing rank at least ten. No approximate rank or approximate inverse is used as a certificate.

This settles the fixed PSD root with its archived invisible-zero embedding. It does not constrain a different invisible extension or a different exact root. No new root search, global fit, or tilt was run.

[Exact verifier](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_psd_cross_audit.py) · [Receipt with determinant and chart bounds](p05_doublet_carrier_spin4_complement_psd_cross_audit-20261202.json).
