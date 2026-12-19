# Theta-nine discriminator: genuine gain, six-row fit, failed holdout

(D=mathrm{row},0-mathrm{row},4) is not a dual obstruction on the allowed global domain. Two actual additional primitives have exact reads (-5024/675) and (176/15) on (D); the source read is (46/525). The four columns together admit a single exact combination on all six sealed rows. The first independent holdout fails with residual (18538i/64491). This rules out that four-column span on seven rows, not the complete allowed space.

## Eligible ambient types at theta nine

The normalizer weight of (Y_n) is (n-7), including the spectator. Thus (Y_9) and its global primitive are at weight (+2). Retain the preceding coupled primitives with their full kernel freedom. Since the null raisers fix (k), (M_k) preserves the compact/joint-cubic conditions. Hence (Y_9-M_kB_8) is compact and joint-cubic as well as (q_0)-closed. The absent ((	heta,lambda+	heta)=(9,13)) homology gives a (q_0) preimage in the full bidegree (Gamma_3otimesLambda^{10}Sotimes S^*). An equivariant splitting exists by complete reducibility over characteristic zero and preserves the weight, compact invariance and common cubic kernel. This is an argument in the full Lorentz-stable bidegree, not in the fixed-(k) image or an active jet.

The joint-cubic top-level lemma from the [previous filter](p05_full32_metric_joint_cubic_filter-20261203.md) gives (2a-2<6), so (aleq3). Orthogonal interlacing through dimension ten forces a tensor shape ((a,b,0,0,0)) for any transverse scalar. For such a shape in this range, its full transverse-scalar subspace has the boost weights of (mathbb S_{(a,b)} U), where (U=langle k,ellangle). Indeed, realize the irreducible as traceless Young tensors. At tensor degree at most six, all transverse invariant tensors are pairings, since a transverse volume tensor requires nine slots. Replace each transverse pairing by the full metric minus the longitudinal pairing. Terms containing the full metric die on projection to the traceless Young space. This makes the Young projection from the longitudinal Schur space onto the transverse scalars surjective. Double interlacing gives (a-b+1) transverse scalars, equal to the dimension of that Schur space, so there is no loss of boost multiplicities. Its doubled boost weights are (-2(a-b),-2(a-b)+4,ldots,2(a-b)). The allowed weight-(+2) types are therefore exactly the candidate shapes
[
 (1),quad (2,1),quad (3),quad (3,2).
]
This is a type filter, not an assertion about the occurrence or multiplicity of each shape in the actual pure-spinor quotient.

## The two tested maps and literal gain

Use the two labelled global polynomials
[
 L_y(v)=K^2,partial_{lambda,Gamma_{2k}v},widetildePhi_0(y),qquad
 y=4eta 	ext{or} 4Pi_T,
 qquad K=	heta^TC	heta/2 .
]
The input (y) is in the ordinary metric coefficient-dual slot, and (Pi_T) is the transverse metric, zero on the longitudinal two-plane. The tilde is the literal polynomial before reducing modulo the cone ideal, so differentiation does not assume an operator descends through that ideal. The completed two-path formula for (widetildePhi_0) is equivariant even before reduction. Its eight transverse generator identities were already archived under 6f931acb. The present check verifies all its arrow entries for the two missing mixed plane generators ((0,2),(1,2)); these and the eight transverse generators generate the full Lorentz Lie algebra. Invariance of (K), covariance of the Clifford direction, and the ordinary chain rule prove that the displayed formula is an intertwiner on (Votimes operatorname{Sym}^2 V). The first polarization belongs to one concrete vector map. The second is a single labelled seed, not an isotypic basis: its trace-free part is obtained by subtracting (9/11) times the first polarization and lies in the allowed vector, symmetric-cubic and hook channels of (Votimes S^2_0 V). The ((3,2)) multiplicity space is untested. Equivalently, one can check cubicity on both inputs directly: (k) is fixed, (4eta) is invariant, and (4Pi_T) has boost zero and is cubically killed in the symmetric square. This explains why both directions are admissible without a vector-only assumption.

At the pinned spectator (Gamma_{2k}e_{20}=2e_5). The checker differentiates the two finite paths by the product rule and takes the two literal interior products at the newly added theta slots. The two full read columns are
[
 egin{split}
 q_0L_{4eta}&=(3832/675, 1688i/225, 104i/27, -3832/675, 328/25, -1232i/675),\
 q_0L_{4Pi_T}&=(-416/225, 32i/225, -96i/25, 416/225, -3056/225, -724i/225).
 end{split}
]
At these words (M_kB_8) vanishes for all previous choices by the same literal support check. Both new (d_k L_y) columns start at theta nine, so they leave every sealed top row unchanged. No source rows from that chart were replayed.

## Shared fit and holdout

In column order (C_{22},C_{013},L_{4eta},L_{4Pi_T}), the common coefficients are
[
 (-407801/1807142400, -34751/41274240, -207/42994, 759/171976).
]
The pivot minor in row order (0,5,2,4) has determinant (5635309568/5625) after removing the two row phases (i). The literal six Gaussian residuals are zero, so these coefficients are unique on this four-column span.

The independent holdout ((0,2,3,5,8,12;17,19,20)) was selected by old primitive support and a new radical word, before reading the source. Its four primitive values are (i(576,-48,3944/675,-6944/225)). The full (Phi_1) source prescription gives (317i/9450), while the fixed combination gives (-7368593i/29020950). Their difference is (18538i/64491). No other new source words were evaluated, and no claim about all other primitive copies follows. In particular (D) itself now has genuine nonzero image.

The bounded cofactor read used 2,163,080,128 counted dense entries and the entire check took 3.73 seconds with 859,799,552 bytes peak RSS. This includes the new mixed-generator check, not another compact or top calculation.

[Receipt](p05_full32_metric_theta_nine_discriminator-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_theta_nine_discriminator.py).
