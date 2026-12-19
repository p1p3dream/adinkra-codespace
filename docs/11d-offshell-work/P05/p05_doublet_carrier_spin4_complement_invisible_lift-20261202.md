# P05: No invisible lift of the fixed visible PSD rank-two witness

The **same fixed visible** \(H_{33}\) that passes both enlarged \(16\times16\) squares has no rank-two PSD extension through the four invisible factor rows that satisfies the two nonscalar tensor cross systems. Both cross systems are exactly inconsistent with the invisible rows free and without any chiral rank caps. This does not exclude a different visible root or a different rank.

## One shared PSD factor with all four invisible rows free

Let \(U\) be the certified \(20\times2\) lift's visible factor with zero invisible rows, and let \(V\) specify arbitrary complex rows at indices \(0,1,18,19\). The extended high block is \((U+V)(U+V)^\dagger\). This represents every rank-two PSD extension of the pinned rank-two visible Gram: the visible part of another factor with that Gram differs from \(U\) by a unitary change of its two columns, which can be absorbed in its invisible factor rows.

In each \(16\times14\) cross rectangle the checker finds exactly 288 \(H_{33}\) terms, each with one visible and one invisible index. Hence the cross corrections use only \(UV^\dagger+VU^\dagger\), not \(VV^\dagger\), while the square detector stays fixed. All 16 real coordinates of the one shared \(V\) are free. No swap-even relation is imposed on them. The literal supports happen to be disjoint: the \((1,3)\) block uses rows 18,19 and the \((3,1)\) block uses rows 0,1. This makes the combined coefficient system block diagonal after ordering the variables, without any extra ansatz.

## Exact real-linear certificate

Reuse the certified nine-pivot charts. For each tensor the seven residual rows on the 14 cross columns must annihilate the detector radical, as must the fixed partial trace of the chiral block. Use a full Hermitian-coordinate chart for that chiral block, with neither rank nor inertia constraints. The raw chiral coefficient matrix with its traces attached has exact real rank 80 before applying the radical equations. Adding the eight real variables for the applicable two rows of \(V\) gives a coefficient-rank ceiling of 88 on each side.

For **each** tensor the checker certifies a nonsingular real \(89\times89\) augmented minor, consisting of the 80 spanning chiral coordinates, all eight invisible coordinates for that side, and the target column. The certificate is valid on a rational enclosure of the same visible root. Four rounded contraction iterations give a radius below \(1.433\times10^{-18}\); the error bounds include both the variable detector graph and the visible-factor dependence of the invisible coefficients. The exact rational Neumann bound on each augmented minor is below \(6.880\times10^{-8}\).

On the selected 89 rows, the signed cofactors of the first 88 columns define the left-null functional, extended by zero to other rows. It annihilates all chiral and invisible columns, but not the target. The stored rational preconditioner permits replay without numerical pivoting.

The rank-four and bottom Schur tests are not reached. No new visible root was sampled and no tilt or full-field solve was performed.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_invisible_lift.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_invisible_lift-20261202.json) · [Left-null certificates and rational preconditioners](p05_doublet_carrier_spin4_complement_invisible_lift_matrix-20261202.json).
