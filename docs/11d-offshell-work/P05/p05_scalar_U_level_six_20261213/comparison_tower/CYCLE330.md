# The five-cycle excludes the ungraded jump at 330

Keep all hypotheses of [RETURN330](RETURN330.md). **Even allowing
mixing of derivative orders, D=330 is impossible.** Thus a nonzero
strict Spin(11)-covariant free deletion of the ordinary incoming N has

    rank_T C >= 331 · 65536 = 21,692,416.

Nothing here asserts that 331 works.

## A short return has to pass through a short intermediate

The remaining ungraded case has head Y=4224 and precisely one further
copy in M, at depth s=4 or 6. Choose an equivariant section of Y.
The actual two-charge map on the section has nonzero projection to
the second copy, by its invariant contraction f0. Its intermediate
28314 component must contribute, by the three-row calculation in
RETURN330. If the 28314 isotypic part of JM lived in J^s M, that
contribution would land in J^(s+1) M, which has no 4224 at all.
Consequently gr M needs a 28314 in some odd depth r <= 5.

## No such layer exists

For any such copy, multiplication and projection would give a nonzero
equivariant map

    exterior^r S tensor Y -> 28314.

Test it on the highest vector y of Y and the lowest covector of
the target, allowing arbitrary exterior arguments. This test is
faithful: the simultaneous group orbit of these lines is dense in
their product (the parabolics contain opposite Borels, so their
Lie algebras sum to the whole Lie algebra). Vanishing there implies
vanishing on both orbits independently, whose spans are the full
two irreducibles.

In doubled coordinates y has weight 33333 of sum 15, and the target
highest weight 44444 has sum 20. In the first layer the only possible
types 4290,17160,37752 have highest weights 42222,44222,44422 of
sums at most 16. The sum is a dominant functional. Thus each charge
with four or five occupied bits, of sum at least three, kills y in
gr M. Any letter can be moved to the first position by exterior
anticommutation. The remaining letters have sum at most one, so
r=5 and every letter has exactly three bits.

These triples are exterior cube of the defining five under SL(5);
the two marked lines are trivial for that group. But there is no
invariant functional on the exterior fifth power of this cube.
Indeed a balanced monomial has each index three times. Replace
the five distinct triples by their oriented complementary pairs,
using the volume form. Each vertex then has degree two in a simple
graph on five vertices, necessarily a five-cycle. Reflect the cycle:
the permutation of vertices is even, hence in SL(5), and that of
the five edges is even too. All five cyclic orientations reverse,
giving total sign -1. Every balanced coefficient therefore vanishes.

[Integer control](ten_cycle.rs) checks the sign directly in the triple
basis for all twelve monomials, without using complementary orientation
for the signs. Independently the four simple raises give a 24 by 12
system with [twelve nonzero pivots](ten_cycle.log).

This finishes the exclusion, not the full irreducibility problem.
It uses neither a graded splitting of the original quotient nor
a lifting of cycles from its associated graded.
