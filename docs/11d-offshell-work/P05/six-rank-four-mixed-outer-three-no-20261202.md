# Mixed original ranks force outer projection rank two on the common-middle kernel

Fix c=0 and full visible rank four with original graph ranks (2,1) or (1,2). The common middle has rank at most one on the rank-one side, and [rank zero is excluded](six-rank-four-rank-two-middle-no-20261202.md). Its kernel H has dimension three. On the rank-two side a TN two-plane would need two probe directions where at most one is available. Thus H meets TN in dimension at most one and its physical outer projection E has dimension two or three. We exclude three without a metric, TN lift, or choice of transverse row.

Write F for the middle-to-outer map on the original rank-two side and G for its partner. Restrict both to the six allowed physical outer coordinates: four free coordinates on the rank-two side and one amplitude per slot on the partner's common graph line [x:y]. Each map has rank four for every graph line: the minor on the four free coordinates is a nonzero constant for each. The joined map is injective before restriction and hence after it. Write K_F,K_G for their two-dimensional kernels.

On H the middle channel has zero original graph. Therefore rank F(E) ≤ 1 and rank G(E) ≤ 2 by the augmented cap of three. If dim E = 3, then K_F lies in E, and G(K_F) already has dimension two by joined injectivity. Hence G(E) = G(K_F). By subtracting an element of K_F from a third basis row we have

    E = K_F ⊕ span(v),    v = αv0 + βv1 ≠ 0 in K_G.

For a physical row on H, stack its first- and last-channel reads on the rank-two side in the two original graph and two middle-probe columns. These rows depend on neither the TN lift nor the invisible coefficients. Call this two-row map D. The stack M on a basis of K_F is four-square; the total augmented rank cap requires rank([M; D(v)]) ≤ 3. In particular det M = 0, which excludes graph infinity and gives one graph quartic in the finite chart. At such a point every solution satisfies

    (α D(v0) + β D(v1)) adj(M) = 0.

If M has rank three, this follows from row containment; if it has lower rank the adjugate vanishes. Flatten the two products into the columns of an eight-by-two matrix. For nonzero (α,β) all its two-minors must vanish. Their exact polynomial gcd with the quartic is one in each orientation. No choice of graph line or projective (α,β) survives.

In the remaining case dim E = 2, H intersects TN in one line. Its two outer TN reads on the rank-two side cannot both vanish by the invertible eight-square. They force the zero-graph slice on that side to be a pure outer line, and consequently its augmented rank is three. Moreover F(E) has rank one: otherwise E = K_F and the [previous three-minor test on K_F](six-rank-four-rank-two-middle-no-20261202.md) contradicts the bound of two on the graph-plus-middle projection on a pure-outer side. Thus E meets K_F in exactly one line. No augmented rank or pure-outer conclusion on the partner is assumed.

[Checker](../../../scripts/offshell11/p05_six_rank_four_mixed_outer_three_no.py) · [Exact gcd certificate and both constant pivots](six-rank-four-mixed-outer-three-no-20261202.json).
