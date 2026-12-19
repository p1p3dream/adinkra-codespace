# The frozen physical null lift has an eighth-power vertex bound

19 November 2026. The global image of the unchanged selected physical curvature map on the exact mass shell now satisfies
\[
\boxed{\mathfrak m^8\mathcal T\subseteq F_{\rm ord}(C)\subseteq\mathcal T}.
\]
This improves the bounds of eighteen and fifteen. It uses the normalized frozen source lift, not a changed prepotential or a new gauge rule. The remaining vertex defect may be smaller or zero.

## Read physical curvature using only high active exterior degrees

At the reference nonzero null momentum, use the ordinary four-form \(G_4=p_*\wedge A^\perp_3\). The independent reduced solution gives the 84 transverse component vectors \(u_\nu\) in the even part of the 256-state active Fock module. On the full regular active matrix algebra a physical state is indexed by a right covector \(\lambda\): its literal four-form component is the rank-one matrix \(u_\nu\otimes\lambda\), times the radical exterior volume. Each active Weyl coefficient of this matrix is, up to a nonzero sign and normalization, \(\lambda(D_Iu_\nu)\). This follows from trace pairing in the active Clifford algebra: the dual of an ordered exterior basis word is a nonzero scalar multiple of that same word.

The exact RTX 4090 replay uses the actual normalized vectors, not random Fock inputs. The degree-14, 15 and 16 active words applied to them give rank **256** modulo 257, so their readout has full column rank in characteristic zero. Degrees 15 and 16 alone have rank **212**: by Clifford volume duality they read the same subspace as degrees zero and one, where the even input spans 84 directions and the odd output has at most 128. The low-degree controls give ranks 212 and 256 for degrees 0 through 1 and 0 through 2. The volume word acts by one scalar on the even component vectors and exchanges active degree \(j\) with \(16-j\) in this trace pairing.

Thus the reference section can be taken to read **only** the coordinates \(p_*\wedge e_\nu\) with all sixteen reference radical exterior labels and active degree \(j\in\{14,15,16\}\). Invert this readout on the 256-dimensional physical quotient, use the authenticated frozen lift, and extend linearly from the selected coordinates. The extension may be averaged over the Spin centre without introducing other degrees or changing the section.

## The inverse chart transport then has only a second-order pole in \(a\)

On the chart \(a=p\cdot n_*=t^2\ne0\), the inverse spin transport is
\[
g_\Sigma^{-1}=t\Pi_-+t^{-1}(\Pi_+-H(v)),
\]
where \(\Pi_+\) projects to the reference radical, and \(H\) maps plus to minus. In an exterior-coordinate row with all sixteen plus slots, those slots must use all sixteen plus input directions. Any term in which an active slot also reads the shear block \(H\) therefore has zero exterior determinant. The exact coordinate factors are \(t^{-16}\) for the plus slots and \(t^j\) for the active slots. For the external form row selecting \(p_*\wedge e_\nu\), the reference \(p_*\) slot uses the inverse \(a^{-1}\) row. Terms in which a transverse slot uses the same input column also vanish by exterior alternation. The resulting inverse-readout powers are \(t^{j-18}\), namely **\(-4,-3,-2\)**. The old bound used \(t^{-18}\) on an arbitrary ambient readout.

The [supported forward lift bound](physical-fk-frozen-null-supported-lift-bound-20261119.md) gives \(t^{-12}\) for the actual frozen representatives. Combining it with this inverse readout gives a maximal pole \(t^{-16}=a^{-8}\). The descended chart section multiplied by \(a^8\) is therefore polynomial. Covariance transports the result to every null chart form, and the eighth powers of those forms span the degree-eight exact-shell coordinate ring by the apolar argument. This proves the stated global image inclusion. The last degree used to generate the annihilating ideal has **35,750** independent null monomials, compared with **2,124,694** at degree fifteen.

The [exact direct-action rank and pole receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-high-active-lift-bound-20261119/direct-action/sealed.json) binds the actual four-form Fock vectors, four replay matrices, GPU ranks, the literal frozen lift and the previous support estimate. This result does not show a nonzero regular lift at every lower degree or supply the independent frozen off-shell \(K\).

The [combined top-volume readout](physical-fk-frozen-null-top-volume-readout-20261119.md) uses just one exterior degree when all three ordinary curvatures are available. It identifies the full selected polynomial target with the independent ordinary Euler curvature module and leaves the same eighth-power bound on the frozen source image defect.
