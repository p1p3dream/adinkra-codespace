# The TN-free one-pure curve has only finitely many possible paired outer lifts

Scope: the [one-pure projected curve](six-rank-four-tn-free-one-pure-curve-20261202.md), with both pure-side graph-plus-middle slot reads on the middle kernel of rank two. This test uses only the common TN lifts of the two generators of the physical outer plane E. It does not certify a transverse lift or a metric at any point.

**Result.** For each choice of pure side, at most 44 finite first coordinates u and u=∞ survive. There are at most two second coordinates v over each u, hence at most 90 projected points per orientation. This includes all chart and denominator exceptions. The exact polynomials are in the [receipt](six-rank-four-tn-free-one-pure-outer-divisor-20261202.json); they are necessary conditions, not 90 verified lifts.

## Eliminate the common TN shifts

Order the four rows by the pure side's outer channels, two basis rows of E per channel. Write P and G for the four-by-two graph matrices on the pure side and the channel-reversed partner. M denotes the partner graph-plus-middle table in its original order, and Q is the same table in the reversed order, so G is the first two columns of Q. Write h and k for the pure and partner outer response lines. On E the two middle-channel responses on the partner are zero on the other basis row and precisely k on the partner basis row.

Because M has rank three, the entire augmented readout (rank at most three) is a graph over its three-dimensional row space in the graph-plus-middle coordinates. Let n be the first column of adj(M) and z=(-n4,n3). Where z1 is nonzero the actual partner middle deviation on its own basis row is t z with t nonzero; its paired outer response is k. On the other basis row this deviation vanishes. On the four outer reads the partner outer output must therefore take the form

    G gamma + s alpha k,       alpha = Q[:,first middle column],     s = 1/(t z1).

Indeed, after subtracting a graph-dependent linear map the middle entries lie on z. The first middle entry divided by z1 recovers the coefficient on z, up to another graph-dependent term absorbed in gamma.

The literal corrected baselines H vanish on physical outer rows and exchange on reversing channels between partners. The pure side has zero middle deviation on E. Consequently the *same* TN outputs on the two sides must form a four-by-four table O such that

    O = G gamma + s alpha k - t B,      O = P gamma_p + lambda h.

Here B is the reversed-channel stack of zD on the partner basis row only, D being the two literal invisible correction maps. For necessity we may forget the reciprocal relation between s and t but not that both are nonzero.

On the open chart where T=[P G] is invertible, let R be the last two rows of its inverse. Eliminating the offsets gives

    O = (G c) h + (I-GR)(s alpha k - t B)

for a free two-entry column c. For each of the two E generators concatenate its two rows of O in pure channel order. Those eight entries must be in the row space of its actual TN join [A B_TN], independently for each generator. Apply a two-column right kernel of that join. This gives four homogeneous conditions on (c1,c2,s,t). The checker forms the resulting four-square, clearing det T in its last two columns. Its determinant must vanish. No TN shift has been silently set to zero; the same row table O was used on both tensors.

## Exact projection and exceptional fibres

On x0=y0=1 put u=x1, v=y1 and let f denote the profile equation. The four-square determinant d has bidegree (9,8) or (7,10), by orientation. In both cases Res_v(f,d) has degree 34 and is not the zero polynomial over the Gaussian rationals. Thus the common shifts fail generically on the curve.

For a complete bound, keep all zeros of that resultant and the two pivot resultants Res_v(f,det T) and Res_v(f,z1). Also keep all zeros of the coefficient of v² in f, so the v=∞ patch is included, and keep u=∞ separately. The square-free union of the finite-u factors has degree 44. Removing the degree-six gcd with the chosen normal-pivot resultant from the degree-34 resultant leaves the recorded degree-28 polynomial; the six removed fibres are retained separately. The curve is a finite double cover in u, so no infinite family hides over any pivot or point at infinity.

**Next test:** recover v on each candidate fibre from f and the appropriate lift equations, changing normal and graph pivots whenever necessary. Require t and s to be nonzero and satisfy the reciprocal normalization. Test the transverse middle generators with the same graph offsets only at points that pass. Other pure-side slot ranks and the case with neither line pure are outside this bound.

[Checker](../../../scripts/offshell11/p05_six_rank_four_tn_free_one_pure_outer_divisor.py)
