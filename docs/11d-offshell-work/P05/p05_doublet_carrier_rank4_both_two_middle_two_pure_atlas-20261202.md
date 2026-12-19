# Both rank-two graphs, full-rank middle: four TN-free pure-probe lifts

Scope: fixed c=0, total and visible rank four, both original graph ranks two, and common middle rank two. This is the TN-free branch in which both augmented graph-zero probe lines are pure outer. It gives a finite set of visible planes for the remaining metric and tensor tests, not a completion.

The common middle kernel H has dimension two. If it meets TN trivially, its physical outer image E also has dimension two. Its two middle-to-outer maps have rank at most one each, by the augmented cap of three, and the joined map is injective. Thus both augmented ranks are three, both middle-to-outer ranks on E are one, and E = rowspan(diag(hL,hR) J), where J is the inverse of the joined eight-square. If the two probe lines are pure outer, the projected graph-plus-middle rows on the two outer channels have rank at most two on each side. This supplies 32 homogeneous 3-minors on the two projective response rows hL,hR.

## Exact finite response atlas

On either boundary where the first response coordinate is zero, the minors multiplied to bidegree (2,2) span all 60 monomials. Full minors at the split prime 1009 prove this span in characteristic zero. In the remaining patch normalize both first coordinates to one. Exact ideal reduction over the Gaussian rationals forces hL=hR=h. Substituting that equality leaves a zero-dimensional ideal of length four. Its lexicographic basis gives an irreducible quartic in the last response entry and unique polynomial formulas for the other entries. These are four exact points, not candidate samples. The parameter obtained by dividing the last entry by i has a real quartic.

## Why the visible plane itself is fixed at each point

The rank-two graph determines a unique graph-to-middle offset matrix beta on each side from E. With the archived middle coframe change mu, the checker gives betaL = mu betaR. The graph and middle equations separate by slot. At each point the full allowed space in each physical outer slot is a line, equal to the corresponding slot projection of E. Thus the whole physical outer projection is E. Subtracting lifts of E makes the two transverse directions pure physical middle without losing any TN shift.

On H the corrected outer reads agree under exchanging the two outer channels between partners, since the middle deviation vanishes. The two graph-to-outer offsets, modulo h, obey four paired equations on the two rows of E and two outer channels. Their four-by-four coefficient matrix is invertible in the quartic field, so both offsets are zero modulo h. All outer-channel probe reads must therefore lie in h. On the two pure physical middle rows the actual middle probes are betaL and mu betaR, respectively, so the corrected paired outer reads agree there as well.

Finally the joined TN outer map [A B] stacked with the two rows (h,0),(0,h) is invertible at all four points. Hence for each of the four pinned physical directions there is exactly one TN adjustment that puts both outer-channel reads in h. The partner imposes the same condition, and the middle-probe equations determine the invisible deviation. This fixes one visible plane per quartic point and covers every allowed lift in this branch. Neither a shared metric nor closure of the full tensor has been claimed. TN-present and non-pure probe cases remain separate.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_middle_two_pure_atlas.py) · [Exact atlas](p05_doublet_carrier_rank4_both_two_middle_two_pure_atlas-20261202.json).
