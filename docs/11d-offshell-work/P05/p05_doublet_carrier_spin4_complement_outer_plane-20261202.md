# P05: Exact rank-four outer plane, and why it does not extend

The relaxed outer radical matrix does **not** have a universal rank-five floor. One common two-plane and two exact affine rectangles give the stacked \(6\times56\) matrix **rank 4**. The same plane fails both the normalized core preflight and the actual invisible lift constraint. This is a rank-four witness for the outer relaxation only, not for the coupled equations.

## Exact rank-four point

In the pinned six-coordinate visible chart take \(P=\ker(R_{0,L}^\dagger)\), normalized with identity in rows 4 and 5. Its entries are in \(\mathbb Q(i)\). For each side, impose
\[
 P^\dagger R_0 Z=0,\qquad P^\dagger R_2 Z=0
\]
on the actual archived 56-dimensional affine rectangle. The checker solves these linear equations exactly and substitutes the two resulting rectangles. The stacked matrix \([R_{0,L}Z_L,R_{2,L}Z_L,R_{0,R}Z_R,R_{2,R}Z_R]\) annihilates the same \(P\) on the left. An exact nonzero four-square minor proves rank four, not just at most four. The plane, both rectangles, affine coordinates and minor are archived. This point uses relaxed invisible coefficients; the zero-invisible restriction does not give the same pass.

## Couple the conditions without choosing a detector-only root

For a general candidate plane \(P\), write \(Y=PX\) with \(X\) invertible and put
\[
 G_{ab}=(K_a TN)^\dagger S_0^{-1}(K_b TN),\qquad
 B_P=P^\dagger(2G_{00}-G_{11})P.
\]
For the PSD rank-two outer-zero, positive middle-core branch, the normalized 20 core quadratics are equivalent on the plane to
\[
 P^\dagger G_{00}P>0,\quad
 P^\dagger(G_{00}-G_{22})P=0,\quad
 P^\dagger G_{02}P=0,\quad
 B_P\succeq0,\quad \operatorname{rank}B_P=1 .
\]
Indeed, choose \(X\) to normalize \(X^\dagger(P^\dagger G_{00}P)X=I_2/4\). The other outer equations are then the displayed equality and vanishing, and the middle core is \(X^\dagger B_P X\). For any nonzero \(w\in\ker B_P\), the remaining middle radical condition is \(w^\dagger P^\dagger R_1 Z=0\) on all 14 columns, on each side. The required factorization \(K=VY^\dagger\) is equivalently \(K\ker P^\dagger=0\). Thus the outer, middle, trace, and invisible constraints use the **same** affine coefficients and common plane. The positive form and both middle equations cannot be replaced by independent per-block fits.

The displayed outer plane has \(P^\dagger G_{00}P=0\) exactly. More generally, any plane meeting either outer factor kernel has singular corresponding compressed Gram and cannot pass the PSD outer normalization. In addition, imposing the exact physical invisible condition together with the two outer equations on the displayed plane gives coefficient rank **56** and augmented rank **57** on each side. This independently rules out this plane even before the middle equation.

No result is asserted about other outer-feasible planes, and no new detector-only root or bottom Schur test was run.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_outer_plane.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_outer_plane-20261202.json) · [Certified plane, rectangles, minor and core data](p05_doublet_carrier_spin4_complement_outer_plane_matrix-20261202.json).
