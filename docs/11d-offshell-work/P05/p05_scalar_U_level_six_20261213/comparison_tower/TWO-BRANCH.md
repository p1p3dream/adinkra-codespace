# Rank transfer without a single-slope assumption

Use the [strict ordinary incoming setup](SUPPORT-FOUR.md).
There is a necessary inequality valid for arbitrary transverse
support, not just a line or a single-degree branch.

## Two branches

Take Spin(10) labels u,v with nonzero P(u),P(v). Choose centered
exterior degrees j,k with j/P(u) different from k/P(v). Let D be
any set of Spin(11) parents branching to both labels such that no
two distinct parents are connected by a vector operator. In particular
one may select a single parity of floor(sum of doubled coordinates / 2):
distinct neighbors differ by a change of two in one coordinate.

Write n(u) for the total multiplicity on u, n(u,j) for the part in
degree j. Then

    sum over R in D of m(R) <= n(u)-n(u,j) + n(v)-n(v,k).

Proof: use the same vertex frame through the first jet on both
multiplicity spaces as in SUPPORT-FOUR. Restrict to the principal
submatrices indexed by D. Identify the copies of each parent's
multiplicity space, using interlacing. The constant term F is
identical on both, since f0 is Spin(11)-equivariant. The first
derivative has no inter-parent terms by choice of D, and is
P(u)L and P(v)L with the **same** block matrix L by the Pfaffian
formula. There is no assumption F vanishes.

In the u block evaluate at parameter t/P(u) and subtract the scalar
jt/P(u). Do the corresponding operation at v with k. Their difference
is t times the nonzero scalar k/P(v)-j/P(u) times the identity, up
to order two. Hence the difference has full rank over Laurent series.
Each submatrix has rank at most the rank of its entire shifted
operator, exactly the corresponding off-slope count by generic
semisimplicity. Rank subadditivity proves the claim. The rescalings
are by constants, not divisions by momentum.

If both Pfaffians vanish, the first derivative within D vanishes.
In that case one can use two independent nonzero constant rescalings
provided at least one subtracted slope is nonzero. The difference
again has full rank when the rescaled slopes differ.

## Application to the four-type screen

[Expanded search](ten_transfer_all.rs) over like-parity labels with
both Pfaffians nonzero or both zero tests the two parent parities.
For a cut to remove part of a cone it must be negative on some ray.
On that ray the sum of off-slope counts must be strictly less than
both total multiplicities, since the common parents supply at most
either total. This is the pruning used here, not a requirement
that each chosen slope be a majority. The [earlier shortlist](ten_twobranch.log)
used only majorities and was exploratory.

[Four cuts](ten_transfer_all.log) on three of the [ten open lists](FOUR-LISTS.md)
result. In each line the coefficients of the inequality use precisely
the displayed index order, and the scalar product must be nonnegative.

    list           u      v     j=k   parity   coefficients
    7,4,3,1       66422  66222   2      0       2 -1  0 0
    27,8,7,1      64444  44444   3      1       1  2 -1 0
    28,27,8,7     55553  55551   2      1       3  1 -1 0
    28,27,8,7     77333  77331   2      1       7  1 -1 0

The last is redundant after the preceding one on this support.
[All-column computation](ten_global_cuts.rs) gives the [full 166
coefficients](ten_global_cuts.log) for each inequality; do not drop
the other terms when adding labels. The [independent check](ten_cut_audit.rs)
enumerates the common parents by interlacing intervals, evaluates
shifted Weyl numerators on the opposite half and checks the sixteen
selected coefficients. The first-coordinate bound 21 suffices:
every transverse highest coordinate is at most 11 before multiplying
by F, whose weights have coordinates of magnitude at most eight;
a vertex highest weight must itself occur on restriction.
[All four sign mutations](ten_cut_audit.log) change the rows.

The new conditions cut rays but do not remove any entire list. For
example the all-one ray of (7,4,3,1), the ray (1,1,2,2) of (27,8,7,1)
and the all-one ray of (28,27,8,7) meet the respective inequalities.
This is not evidence for a lift on those rays.
