# Neither-pure (2,2): two exact off-diagonal H witnesses, neither transverse

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, TN-free and neither graph-zero probe line pure. The earlier [diagonal certificate](p05_doublet_carrier_rank4_both_two_nonpure_rank4_reciprocal-20261202.md) bounds the feasible normal closure by two; this note supplies two actual points of that feasible image away from the diagonal. Neither extends to a full four-plane. No metric is fitted.

## Two (1,1) sections and the scale incidence

On x0=y0=1 choose the two projective sections

    x0 y1 − x1 y0 − x0 y0 − x2 y3 = 0,
    x0 y2 − x2 y0 − 2 x0 y0 − x3 y3 = 0.

They set y1=x1+1+x2 y3 and y2=x2+2+x3 y3, leaving coordinates (x1,x2,x3,y3). Use the two response determinants, the common-TN scale determinant, and q=sL tL−sR tR as the four equations. Recover both response rows and the normalized projective scale line by fixed three-square pivots. In particular the scale vector is not assigned separately to the two tensors. The response and complete profile ranks are three, both graph ranks are two, and the joined graph is invertible.

At the split prime 13 with i=5 there are two explicit roots in the indicated chart:

| Residue (x1,x2,x3,y3) | Four-equation Jacobian determinant | Projective scale residue |
| --- | ---: | --- |
| (2,6,10,5) | 9 | (3,1,3,1) |
| (3,10,12,6) | 3 | (3,10,4,1) |

The verifier binds the exact Gaussian-rational formulas and checks their denominators and all pivot determinants at 13. Both roots have nonzero common product. The normalized scale on each branch is obtained by multiplying the projective vector by alpha with alpha² times that product equal to one. The two signs of alpha have simple roots with residues ±3 and ±6 respectively. The chart equations are proper at both points by the unit Jacobian; no claim is made about the rest of either section.

These are characteristic-zero witnesses, not an inference from a finite-field pass. Multivariate Hensel gives exact solutions of the four rational equations in the 13-adic completion, with the selected normalizations. The points are algebraic over Q(i): at the lifted root the Jacobian remains invertible, so differentiating the rational equations over Q(i) kills the differentials of all four coordinates. The finitely generated field of the coordinates therefore has transcendence degree zero. The algebraic points admit complex embeddings. The simple square-root equation gives the two actual scale normalizations. In both cases the outer graph offsets and common TN additions follow from the invertible graph join and the literal injective TN map; the common-shift equations put the outer table in the image of that map.

The receipt records the coordinates, scale tuples, offsets and common TN rows modulo 13, 169 and 2197, together with the pivots and Hensel traces that specify the exact witnesses. Both physical slots have two independent profile constraints in characteristic zero. For the first witness the second slot drops rank at the residue, but its two-minor is 585 modulo 2197 and hence nonzero in the lifted field. The second witness has both slot pivots already at 13. Neither witness is a zero-product boundary. A unit two-minor of [A x,y] on each residue also certifies that the witnesses are genuinely off the earlier diagonal.

The rank-four Jacobian of the four equations after restricting to the sections implies rank four already in the six-dimensional affine normal chart. On the open pivots used here, the four equations and scale nonvanishing are equivalent to H compatibility. Thus the feasible normal image contains a smooth two-dimensional germ at each witness. Combined with the prior upper bound, its projective closure has dimension **exactly two**, though this does not count any components or identify whether the two witnesses lie on the same one.

## Transverse obstruction for both scale signs

For a prescribed physical middle generator m, keep all eight physical outer entries, the six common TN shifts, and the two literal middle-probe entries on each side. This gives 18 unknowns. In the two outer channels require the normal equation and the predicted four-entry outer read on each tensor. Do the same in the middle channel, using the actual right middle coframe. The equations are linear once the H witness and scale normalization are fixed.

The two exact H rows translate any transverse solution and provide two independent homogeneous kernel vectors: their physical outer projections are independent because the joined physical probe map is invertible and both responses nonzero. Thus the exact coefficient rank is at most 16. For each witness and both scale signs, the checker retains all 18 columns, obtains a coefficient rank-16 minor and a unit rank-17 augmented minor for each of the two middle generators. The respective augmented determinants are 3 and 5 for the first witness, and 8 and 7 for the second, in the recorded row and column orders. These unit minors lift to characteristic zero against the exact coefficient upper bound. Allowing all TN shifts and both middle deviations cannot repair either point.

This constructs genuine H-level lifts but excludes their transverse extensions before any shared-core calculation. It does not eliminate the off-diagonal residual locus, its lower-rank response fibres, exceptional pivots, or zero-product limits elsewhere. No other one-pure or TN-present case is tested.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness.py) · [Hensel and transverse receipt](p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.json).
