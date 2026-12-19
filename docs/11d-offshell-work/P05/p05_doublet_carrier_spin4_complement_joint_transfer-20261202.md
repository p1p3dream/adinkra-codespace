# P05: The nonzero high branch requires a nonzero \((3,3)\) block

For the fixed pure-time return family, the complement Gram **cannot** meet any of the three rosters with its \((3,3)\) block zero, even when both high chiral blocks are allowed arbitrary nonzero values. This is a rank-only exclusion independent of their rank-four caps. It strengthens the earlier joint-zero and one-chirality exclusions. The general branch with \((3,3)\) nonzero is not excluded.

## Joint transfer on the nonscalar restrictions

The previously sealed vector transfer is reused, not recomputed. The checker extends the same 664 independent high coordinates to the nonscalar exterior restrictions of the singlet and both tensor isotypes. It constructs their actual factored highest-weight bases, verifies them against the archived chart, and checks 4,400 additional exact cells against the two saved literal corrections.

For each isotype the form remains \(S_0+\operatorname{unvec}(\Phi h_I)\) with the **same** high coordinates. The following entries are exact ranks of literal minors unaffected by the indicated allowed changes, not results of independent low-rank fits.

| High blocks allowed nonzero | \((1,1)\) | \((1,3)\) | \((2,2)\) | \((3,1)\) |
| --- | ---: | ---: | ---: | ---: |
| \((2,4)\) only | 18 | 14 | 24 | 14 |
| \((4,2)\) only | 18 | 14 | 24 | 14 |
| \((3,3)\) only | 2 | 6 | 12 | 6 |
| Both chiral blocks, \((3,3)=0\) | **16** | **14** | 16 | **14** |
| \((2,4)\) and \((3,3)\) | 2 | 2 | 12 | 6 |
| \((4,2)\) and \((3,3)\) | 2 | 6 | 12 | 2 |
| All three | 2 | 2 | 4 | 2 |

In the fourth row, the tensor minor of rank 14 exceeds \(c=0\)'s cap of nine (and \(c=1\)'s cap of 12). The singlet minor of rank 16 exceeds the singlet caps of 12 and three for \(c=1,2\). The exact determinant and indices of each selected minor are recorded.

## A necessary bound on \((3,3)\) alone

The same minors give a magnitude condition independent of both chiral blocks, because their transfer coefficients vanish there. For a selected square detector let \(Z_0\) be its nonsingular value at \(H_{33}=0\), \(r_0\) its size, \(u\) the given roster cap for its isotype, \(\rho^2=\|Z_0^{-1}\|_{1,\mathrm{bd}}\|Z_0^{-1}\|_{\infty,\mathrm{bd}}\) the exact squared operator-norm bound from Gaussian row and column sums, and \(\beta^2\) the squared Frobenius bound from the restricted \(H_{33}\) transfer coefficients. A rank-\(\le u\) detector has at least \(r_0-u\) orthonormal null vectors. The perturbation agrees with \(-Z_0\) on those vectors. With \(\operatorname{rank}H_{33}\le7-c\), this gives
\[
 \|H_{33}\|_2^2 \ \ge\
 \frac{r_0-u}{\rho^2\beta^2(7-c)}.
\]
The exact squared-norm lower bounds are in the mandatory-\((3,3)\) receipt. Their decimal values in the pinned chart are:

| Roster | Best detector used | Lower bound on \(\|H_{33}\|_2^2\) |
| --- | --- | ---: |
| \(c=0\) | \((1,3)\), rank 14 vs cap 9 | \(7.1749\cdot10^{-7}\) |
| \(c=1\) | \((1,1)\), rank 16 vs cap 12 | \(0.354585\) |
| \(c=2\) | \((1,1)\), rank 16 vs cap 3 | \(1.382882\) |

This is a necessary size condition at the actual \((3,3)\) rank caps, not an upper bound on its allowed amplitude. Large nonzero \((3,3)\) blocks with the required ranks remain unclassified. No global fit, tilt, or new roster was used.

[Joint checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_joint_transfer.py) · [Mandatory \((3,3)\) checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_require_33.py) · [Joint receipt](p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json) · [Transfer matrices](p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json) · [Mandatory \((3,3)\) receipt](p05_doublet_carrier_spin4_complement_joint_transfer_require33-20261202.json).
