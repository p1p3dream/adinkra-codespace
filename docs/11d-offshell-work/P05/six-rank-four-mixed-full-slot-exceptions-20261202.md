# The two exceptional mixed graph coordinates also fail when both physical slots have rank two

Scope: fixed c=0, full visible rank four, original graph ranks (1,2) or (2,1). Suppose the physical outer plane E projects with rank two into each physical slot. The [graph determinant](six-rank-four-mixed-both-full-slots-20261202.md) leaves two rational partner coordinates in each orientation. This test excludes all four cases over the complex numbers.

At each coordinate the homogeneous two-square amplitude system has rank one, fixing the line k in E on which F vanishes. The two three-by-four slot readout maps have ranks 3 and 2, in one order or the other. The rank-three map is injective. On the rank-two slot projection of E it spans the common readout plane, since the combined readouts have rank at most two. The two slot reads of k are independent and thus pin this plane directly. Taking its preimage in each allowed physical slot gives dimension two in each. Their direct sum U has dimension four and contains k.

Any E is now spanned by k and a row v nonzero modulo k. In homogeneous coordinates on U/k, impose the TN quadratic on h=vF and the four three-minors of the stack with rows h, kG, vG. The latter implement the necessary inclusion of h in G(E), not any purity assumption on the partner slice. These homogeneous quadratics are unchanged as zero conditions by adding a multiple of k to v. On each of the three charts set one coordinate to 1. In all twelve chart tests the exact Gröbner basis over the Gaussian rationals is [1]. Thus no such second row exists over any extension; no metric fit is needed.

This closes both-full-slot mixed planes, not the mixed cases with only one rank-two physical slot, the original (2,2) graphs, or the general completion problem.

[Checker](../../../scripts/offshell11/p05_six_rank_four_mixed_full_slot_exceptions.py) · [Patch results](six-rank-four-mixed-full-slot-exceptions-20261202.json)
