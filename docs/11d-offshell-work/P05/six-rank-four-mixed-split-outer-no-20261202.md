# Neither mixed orientation admits a split outer two-plane

Scope: fixed c=0, full visible rank four, original graph ranks (2,1) or (1,2). Both [augmented ranks are three](p05_doublet_carrier_rank4_mixed_two_aug_caps-20261202.md). By the [outer-dimension test](six-rank-four-mixed-outer-three-no-20261202.md), the kernel H of the common middle graph projects onto a physical outer two-plane E, with TN intersection a line. The middle-to-outer readout F on the original rank-two side maps E onto a nonzero pure outer probe line h. On the TN generator the middle deviation is zero on that side, and its two outer responses lie in h and are not both zero. Write G for the middle-to-outer readout on the partner.

**Physical slot split.** Parametrize the rank-one partner graph by [x:y]. In the six allowed physical outer coordinates ker F has dimension two; its two basis rows in the checker use the partner amplitudes as free coordinates. Let k be a generator of the line E intersect ker F and use [p:q] for its two coefficients. On the unrestricted four coordinates of each single slot the literal F is invertible. Thus k has nonzero projections k0,k2 on both slots. If both slot projections of E have rank one, E is the span of those two disjointly supported rows. In this case h can be taken equal to k0 F = −k2 F, nonzero.

Two necessary equations now depend only on the two projective coordinates [x:y],[p:q]:

1. With A,B the two reduced TN outer maps and N a two-column kernel frame of [A B], split into four-row halves N0,N2, the TN generator requires det([hN0; hN2]) = 0. This follows because its reduced outputs are multiples of h and not both zero.
2. Stack h, k0 G and k2 G. The resulting three-row matrix must have rank at most two. This is automatic if G(E) has dimension at most one. If G(E) has dimension two, the partner's graph-zero slice projects isomorphically onto G(E). Its TN middle-channel row has zero outer projection, so its middle deviation is zero as well. The reduced partner outer maps exchange A and B, forcing h to belong to G(E). This step does not assume that the entire partner slice is pure outer.

In each orientation the determinant in (1) and the four three-minors in (2) generate the unit ideal over the Gaussian rationals on the finite patch and both single-infinity patches. At the double-infinity corner a nonzero literal equation excludes the point. Thus there is no split plane, without imposing a transverse-row lift, metric or sign. **At least one of the two slot projections of E must have rank two.** This is a restriction on physical slot projections, not on original graph labels.

[Checker](../../../scripts/offshell11/p05_six_rank_four_mixed_split_outer_no.py) · [Exact patch results](six-rank-four-mixed-split-outer-no-20261202.json).
