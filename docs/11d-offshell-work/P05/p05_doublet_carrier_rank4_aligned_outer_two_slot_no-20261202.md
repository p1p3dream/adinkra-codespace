# P05: Each outer slot must have rank one in the aligned (2,2) response branch

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), augmented ranks (3,3), nonzero aligned common middle, and outer projection E of rank two over the common-middle kernel. Here both middle-to-outer response ranks are two. Neither of the two physical outer slots can have rank two on E. Therefore E is the direct sum of one line in the first slot and one line in the last slot.

## The shared TN line supplies a common outer probe direction

Since both response ranks are two, each graph-zero probe slice projects injectively onto the outer probes. The common TN line has zero middle probe deviation on both sides. Its two outer rows, qA and qB, cannot both vanish, and the partner TN maps exchange A and B exactly. Both rows therefore lie in the intersection of the two outer probe planes. On each side they are pure outer, so projection of the augmented mismatch onto graph plus middle probes has rank at most two.

In the homogeneous aligned frame on the four physical amplitudes the two middle-to-outer maps are related by the exact identity M_R = J M_L, where J reverses all four amplitudes. The homogeneous determinant of either map is a nonzero multiple of the aligned quartic P. This identity and the graph-plus-middle rank bound suffice for the slot test.

## A rank-two slot pins the other slot or kills it

Assume one physical slot has rank two on E. On each side take the two rows from its graph-plus-middle projection and their cross product. The opposite slot must satisfy both resulting scalar constraints wherever the normals are nonzero; if a normal vanishes its constraint is identically zero and is still necessary. Their combined two-square determinant is a quartic F with two rational factors and one irreducible quadratic. F and P are coprime, and neither has a root at infinity.

* **Away from F** the opposite slot must vanish. Then E is the entire active physical slot. The two projected probe planes have no common direction except at P, as their joined four-square determinant is proportional to P. At every root of P their intersection is exactly a line. Its pinned generator h fails the TN line test below.
* **At F** the opposite-slot constraint has rank one at every root, including cases where one normal vanishes. A zero opposite slot would again give no common probe response, since P is nonzero. So the opposite slot is the pinned line. Both middle-to-outer maps are invertible. A nonzero common probe direction must come from the line E intersect EJ. This line is invariant under J, since E is not J-invariant when its slot ranks differ. Thus its generator has sign +1 or -1 under reversal, and its two slot components are fixed up to scale by the pinned opposite slot. The corresponding h fails the TN line test at every factor and both signs.

For the TN test let N span the two-column kernel of the joined TN map [A B], and split its rows into N_A and N_B. If a nonzero TN row has both outputs in span(h), some nonzero pair of scalars kills the two rows hN_A and hN_B. The checker gives a unit determinant modulo the relevant factor for each of those pinned h lines. It stores the exact polynomial inverses. This proves the exclusion over every complex graph point, not only real ones.

**Surviving shape.** Each slot of E must have rank one. Away from P, a nonzero common probe direction then forces E = EJ: two distinct direct sums of slot lines related by reversal cannot share just one slot line, since equality in one slot implies equality in the other. The two slot lines are reciprocal in the signed frame. At P the maps are singular and the reversal conclusion is not imposed. Neither the residual six-probe lifts nor the metric and core test are settled here.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_outer_two_slot_no.py) · [Field inverses and chart determinants](p05_doublet_carrier_rank4_aligned_outer_two_slot_no-20261202.json).
