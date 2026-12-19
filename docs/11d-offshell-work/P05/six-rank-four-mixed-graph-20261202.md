# Rank four with rank-two visible compression: constrain the extra mixed direction

For the fixed c=0 returns, write H33 in visible and invisible blocks as [[A,B],[B†,D]]. This test concerns total rank four with rank(A)=2. Let k be the rank of B modulo im A. Schur elimination gives 2+2k ≤ 4. If k=0 the [rank-two protected-square and cross contradiction](six-total-three-closeout-20261202.md) applies regardless of D. Thus k=1 in this stratum: B=AT+v z, where v is outside im A and z is a nonzero four-entry row. The two tensor sides use disjoint pairs of z.

The protected 16-square on either tensor uses only A. The rank-two square identity gives rank 8+2s+t, where s is the graph mismatch of im A and t the restricted core rank. The cap nine forces s=0 and the square rank is eight or nine. In its graph-subtracted coordinates the two graph rows are zero. All cross columns must lie in its image: a single independent column outside would add at least two to the full Hermitian rank. Therefore the corresponding graph rows of the cross columns must vanish.

On the six archived chiral-free columns, the baseline already has zero graph rows. The mixed contribution AT has zero graph rows because its columns lie in im A. The only remaining contribution, up to an overall sign, is

    [ Q0 v , Q1 v , Q2 v ] ( z0 C0 + z1 C1 ),

where (z0,z1) is that side's pair and C0,C1 are its literal three-by-six transfer coefficients before inverse metric weights. The minors on columns (0,2,4) and (1,3,5) are nonzero constants times z0³ and z1³ respectively. If the pair is nonzero, the three-by-six matrix is surjective onto the three channel coordinates, forcing every Qa v to vanish.

**Consequence.** On each active side, v belongs to its ten-dimensional graph kernel. If both pairs are active, v belongs to the six-dimensional common kernel TN, independently of the choice of representative modulo im A. At least one pair must be active. This does not rule out the stratum, determine the invisible block, or constrain visible compression rank three or four.

[Checker](../../../scripts/offshell11/p05_six_rank_four_mixed_graph.py) · [Exact minors and kernel dimensions](six-rank-four-mixed-graph-20261202.json).
