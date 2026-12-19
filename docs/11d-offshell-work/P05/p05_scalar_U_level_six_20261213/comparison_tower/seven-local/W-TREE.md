# W=3311: five-channel torus set and loop prices

Hand-only local result. Work under the strict free-deletion first-jet identities of TOP-FOUR and FIVE-MIXED. Use the archived nonzero edges in the graph 3311 of ten_grid.log without recomputing it. Write H2=4200, H3=4220, H4=4222 and K2=4400, K3=4420, K4=4422. The K_i notation here denotes **types**, not kernel spaces.

## Smallest set detected by this extremal-weight comparison

Take the transverse torus with doubled-coordinate functional (2,2,1,1). The opposite spin weights +/- (1,-1,1,-1) have weight zero and pair nontrivially, so a suitable sum gives a torus-fixed unit charge q. A pure W top line has an input of weight 14. The exterior channels G2,G3,G4 have maxima 8,10,12, and H2 has maximum 12. The remaining channels H3,H4,K2,K3,K4 have maxima 14,16,16,18,20. Thus on either sign a pure W line must hit **at least one channel in**

    R = {H3,H4,K2,K3,K4}.

Indeed if all its first projections there vanished, q would kill its weight-14 input. This statement does not require each of the five individual channels on every line.

This five-set is minimal for the maximum-weight torus method. For a Weyl-sorted nonnegative torus x1>=x2>=x3>=x4, the max of H3 minus the max of W is x1-x2+x3-x4>=0; for K2 it is x1+x2-x3-x4>=0. H4,K3,K4 have maxima at least those of H3 or K2. Thus no other torus can exclude those five by a strict maximum comparison. The chosen torus does exclude every other channel. In particular the previous (3,-1,-1,-1) torus is weaker here: H2 reaches the W extremum there.

The induced nonzero-edge graph on R is the square H3-H4-K4-K3-H3 with leaf K2 attached to K3. H4 and K4 have positive diagonal loops.

## Pure W top: a uniform connected-tree price

For a top of w copies of W let delta_i be the surplus at node i. Let A_i,D_i be the two W kernel multiplicity spaces and B_i=Ann(D_i). Each edge i--j gives A_i contained in B_j and A_j contained in B_i. At a loop A_i is contained in B_i. The zero-product capacity bound is ell_i=dim B_i-dim A_i <= delta_i.

Take any spanning tree of R rooted at one of its two loops r. Start the union-minus-intersection gap at ell_r. Each time a vertex j is adjoined to its parent i, the old intersection is inside B_i and the old union contains A_i. For the root this is the loop; otherwise use the edge to its already adjoined parent. The two new edge inclusions bound the shrinkage of the intersection by dim B_i-dim A_j and the growth of the union by dim B_j-dim A_i. So the gap grows by at most ell_i+ell_j. At completion both common kernels vanish by the torus test. Hence the gap is exactly w, and

    w <= delta_r + sum_(tree edges i--j)(delta_i + delta_j).

Every rooted tree gives a valid linear price. For instance the path K2-K3-K4-H4-H3 rooted at K4 gives

    w <= delta_K2 + 2 delta_K3 + 3 delta_K4 + 2 delta_H4 + delta_H3.

In particular the five nodes cannot all be tight. If just one node j of R is allowed surplus, then delta_j>=w for j=H3,H4,K2,K4: deletion of any one of these leaves a connected graph with a loop, and j can be made a nonroot leaf of a spanning tree. For j=K3 the leaf K2 is disconnected by deletion, so this graph argument alone gives 2 delta_K3>=w, by a path with K3 of degree two. If H2 is also tight, adjoin it: its nonzero edges to K2 and H3 reconnect the complement of K3, and then the price strengthens to delta_K3>=w. This is a necessary price, not a sharpness or existence claim when K3 is the only paid node.

## Optional mixed-top version (S+Z+W only)

The K nodes are W-exclusive. H3,H4 can also have Z copies and cannot simply be treated as exclusive. Let A,D be the intersections over K2,K3,K4 of their W kernel spaces; put g=w-dim A-dim D. The exclusive path rooted at K4 gives

    0 <= g <= delta_K2 + 2 delta_K3 + 2 delta_K4.

The H_j--K_j cross edges, j=3,4, confine the W projections of the H_j kernels to Ann(D) and Ann(A) on the respective sides. After quotienting by the pure W radicals A,D, their common ambient multiplicity is paired perfectly in dimension z+g, where z is the number of Z copies. The H4 diagonal is nonzero on each spectator, so its projected kernel dimensions sum to at most z+g. Capacity gives a lower bound z+w-delta_H4 before quotienting. Thus the H4 intersections cut at most delta_H4 dimensions in total from the anchor pair A,D.

The H3--H4 transfer is nonzero on both spectators. It induces an invertible pairing on these same quotient spaces; the two opposite H3 projections annihilate the H4 projections in the corresponding cross pairings. The latter have dimension sum at least z+g-delta_H4, by capacity and removal of at most dim A+dim D. Consequently the H3 projections have combined dimension at most z+g+delta_H4. Using H3 capacity before quotienting, the H3 intersections cut at most delta_H3+delta_H4 dimensions in total from the anchor pair. After both cuts the common pure W kernels vanish by the same torus separation. Hence even with these lower spectators,

    w <= g + delta_H3 + 2 delta_H4
      <= delta_K2 + 2 delta_K3 + 2 delta_K4 + delta_H3 + 2 delta_H4.

This uses nonzero diagonal H4 on both Z and W and the H3--H4 and H_j--K_j cross pairings for the stated spectators only. It does not assume that the shared kernels split, or that the relative Z and W transfer scalars are equal. The S spectator contributes to none of these five channels. No analogous assertion for additional unexamined top species is needed.
