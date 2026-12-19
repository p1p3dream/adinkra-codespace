# P05: Coupled positive-plane atlas with all linear rank strata

The coupled test is reduced to **three exact charts in 16 real plane coordinates each**, with all rectangle and physical-lift variables conditionally eliminated. Each chart has a certified **nonzero augmented-minor exclusion**. The common zero loci and singular strata are not decided. There is no coupled witness yet and no roster-wide exclusion.

## Coordinates and the common core

The checker verifies the supplied rational congruence \(D^\dagger G_{00}D\) and the three positive pivot rows. If a two-plane is \(G_{00}\)-positive, those three coordinates have rank two on it: a plane vector with all three zero would have nonpositive norm. Hence some pair \((0,1),(0,2),(1,2)\) can be normalized to identity in \(\widetilde P=D^{-1}P\). The eight remaining complex entries parameterize the chart.

In each chart enforce
\[
 A_P=P^\dagger G_{00}P>0,\quad
 P^\dagger(G_{00}-G_{22})P=0,\quad
 P^\dagger G_{02}P=0,
\]
\[
 B_P=P^\dagger(2G_{00}-G_{11})P,\qquad
 \det B_P=0,\quad \operatorname{tr}B_P>0 .
\]
With \(B_P\) Hermitian, the last two conditions mean PSD rank one. They are precisely the middle-core condition after normalizing \(A_P\). The literal partner \(G\) relations are checked exactly, so a single \(P\) controls the two core forms, not two independent plane choices.

## Physical lift and conditional rank elimination

After the existing graph elimination, the chiral image has exact real dimension 32 per side, whereas all 24 relaxed invisible coefficient coordinates were free. Replace the latter by the **actual** lift
\[
 K=V P^\dagger,\qquad V\in\mathbb C^{2\times2}
\]
for the corresponding invisible row pair. This uses eight real variables per side; together the two pairs are the one full invisible factor (without a swap-parity constraint). Each remaining affine rectangle is \(Z=Z_0+F_{\rm ch}u+F_K\operatorname{realvec}(V P^\dagger)\), with the original spectator traces already built in. Only the chiral rank caps are relaxed in this linear elimination.

Act on this rectangle with
\[
 \begin{bmatrix}
 P^\dagger R_0\\
 P^\dagger R_2\\
 \operatorname{adj}(B_P)P^\dagger R_1
 \end{bmatrix}.
\]
On the positive rank-one stratum, the last two rows encode exactly the one middle radical row; one is redundant. This is polynomial in the chart coordinates without dividing by any component of the middle vector. Realification yields a \(168\times40\) coefficient matrix \(C(P)\) and right-hand side \(b(P)\) per side.

The conditional elimination keeps **all ranks \(r=0,\ldots,40\)**. In particular, putting \(g_j=e_j(C^{\mathsf T}C)\) and \(h_j=e_j([C\mid b]^{\mathsf T}[C\mid b])\), the test on stratum \(r\) is exactly
\[
 g_r>0,\qquad g_{r+1}=0,\qquad h_{r+1}=0,
 \quad g_0=1,\quad g_{41}=0.
\]
These are real polynomial conditions by Cauchy–Binet and include the singular pivot branches. A supplied exact plane can also be conditionally eliminated by the checker's rational row-reduction option, with the affine preimage returned when it exists. A pass still needs the chiral rank caps and subsequent bottom conditions.

## Scoped determinant exclusion in each chart

A literal \(41\times41\) augmented **outer** determinant is selected and archived as a polynomial in each chart. Any solution of the full coupled test must lie on its zero locus. To show these are not merely zero polynomials on the core conditions, the already certified enlarged-square core root is used as a reference, with no new solve. All three positive chart normalizations are nonsingular on its rational enclosure. Exact rational bounds certify the three selected determinants as nonzero there; the largest uniform Neumann bound is less than \(0.000674\). Since the obstruction already occurs on the outer subset, adding the middle condition cannot remove it.

This is an exact exclusion of the nonzero-minor regions, not of an entire chart. The determinant-zero regions, including lower-rank coefficient strata, remain unresolved. No new detector fit, bottom solve, or tilt was run.

[Exact checker and conditional eliminator](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_plane_atlas.py) · [Receipt](p05_doublet_carrier_spin4_complement_plane_atlas-20261202.json) · [Factorized chart systems and minor certificates](p05_doublet_carrier_spin4_complement_plane_atlas_matrix-20261202.json).
