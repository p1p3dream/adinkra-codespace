# Fixed c=0 returns: the total H33 rank must be at least four

**Result.** Neither tensor can be omitted from the test. Together their required rank-nine caps exclude every total H33 rank through three for these fixed returns. With the c=0 roster cap seven, the remaining total ranks are 4, 5, 6 and 7. This does not settle any higher rank, any changed return, or off-shell closure.

## If the visible compression has rank three

For total rank at most three, this is the nondegenerate three-column factor case. The [joint saturated](p05_doublet_carrier_rank3_joint_outer_no-20261202.md) and [one-sided saturated](p05_doublet_carrier_rank3_partner_line_audit-20261202.md) obstructions remove all mismatch pairs with a two. The [double-zero](p05_doublet_carrier_rank3_double_zero_closed-20261202.md) and [mixed mismatch](p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.md) arguments remove every pair with a zero. In (1,1), the [zero-middle lift obstruction](p05_doublet_carrier_rank3_middle_zero_lift_no-20261202.md) leaves aligned graph lines with nonzero common middle covector m.

The two-plane ker(m) has outer projection of rank zero, one or two. At zero it lies in TN, excluded by the [two-plane obstruction](p05_doublet_carrier_rank3_one_side_tn_intersection-20261202.md). At one, the [signed outer/middle probe test](six-rank-three-signed-outer-middle-no-20261202.md) excludes both signs. At two, [the last four projected graph points fail](p05_doublet_carrier_rank3_nonzero_middle_outer_two_no-20261202.md): a pinned three-by-three minor in a required rank-two matrix is a unit modulo the aligned quartic. This exhausts the case split without imposing a metric signature.

## Why total rank three with fewer visible directions does not escape

Write the full Hermitian high block in visible and invisible coordinates as H = [[A,B],[B†,D]]. If rank(A) is zero or one, the three channel updates have combined rank at most three. They cannot lower the nonsingular rank-14 detector to rank nine.

Let rank(A)=2. In a basis that splits off the nonsingular part of A, Schur elimination gives rank(H) at least 2 + 2k, where k is the rank of B projected modulo im(A). Indeed the residual has a zero visible corner paired with an off-diagonal block of rank k; restricting to k paired rows and columns gives a nonsingular 2k-square. For total rank at most three, k=0. Write B=AT. The rank-two Hermitian matrix

    H' = [ I ; T† ] A [ I , T ]

therefore agrees with H on every visible and mixed entry. Only the invisible principal block can differ. This step does not presume a definite metric.

The [support checker](../../../scripts/offshell11/p05_six_total_three_closeout.py) reads the literal transfer. On each tensor the 16-square uses 864 H33 terms, all visible-visible. Both orientations of the mixed rectangle use 288 terms each, all visible-invisible. Consequently H and H' give identical protected squares and cross rectangles with the chiral data held fixed. Their complementary bottom blocks need **not** agree. The [rank-two outer-zero proof](p05_doublet_carrier_spin4_complement_graph_core_no-20261202.md) and [outer-rank-one proof](p05_doublet_carrier_spin4_complement_outer_rankone_no-20261202.md) already contradict the square and cross conditions before using any bottom equation. In particular at square rank eight or nine a cross column outside its image would add at least two to the full rank, violating the cap. Changing D cannot remove the obstruction.

[Support counts and case-receipt hashes](six-total-three-closeout-20261202.json). The closeout checker binds the existing case certificates; it is not a fresh replay of every upstream proof.

## Next calculation

Start at total rank four. A visible rank-two compression can now have k=1, so the rank-two replacement above no longer covers that case. Separate the compression ranks and this off-image cross term first. For a nonsingular four-column factor on the literal 22-square the baseline has rank 14, the three-channel metric rank is 12, and the rank formula becomes 2 + 2ŝ + t ≤ 9. Thus ŝ ≤ 3, not the rank-three bound of two. Here t is the rank of the core restricted to the augmented mismatch kernel. Use the new budget before testing graph planes or fitting a metric.
