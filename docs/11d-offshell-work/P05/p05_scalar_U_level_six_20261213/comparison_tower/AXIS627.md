# A rank-two spectral filter detects a required long chain

For strict covariant free deletions as in [VECTOR615](VECTOR615.md),

    rank_T C >= 627 · 65536 = 41,091,072.

This is an ungraded necessary condition on the discarded quotient.

## What axis singlets require at 615

[The unique row](ten_next_band.log) has packages 1, two 10, four 45,
one 54 and three 120. Its [singlet degrees](ten_axis615.log) are
0001 | 4446. As in [BAND497](BAND497.md), restrict B=f(tv) to these
eight singlets. The generic B/t is diagonalizable, with eigenvalues
±8 once and ±6 three times by [exterior degree](ten_singlets.log).
Consequently det B has order eight and

    rank(B² - 36 t² I) = 2.

The constant on degree four must have nonzero square. Indeed the
fourth elementary coefficient of B has order at least four.
Of the principal quartets only 0001 can give a term below order
four, so its determinant has order at least four. Any full
determinant permutation crossing the displayed cut has order at
least ten. Thus the 4446 determinant must have order at most four.
Its row and column for degree six each require order at least two
(if the diagonal is used, the remaining nilpotent triple needs
at least two). In a Jordan frame for 444, a square-zero constant
would allow at most one constant entry. Then even a term using
the diagonal at six costs at least six. This proves the assertion.
[Exhaustive support check](ten_615_check.rs) checks all principal
quartets and all 40320 permutations in triangular frames, before
any cancellation. With at most one constant in 444 the full
*uncancelled* local minimum eight is raised to ten by the 0001
determinant bound.

On the scalar triple, by contrast, the square of the constant is
zero. Otherwise in B² - 36 t² I pick one unit entry each from
000 and 444, then append row and column six. The order bounds are

    0 4 6
    4 0 2
    6 2 2

with exact diagonal orders: on six the B² entry is O(t^4).
Only the diagonal product contributes at order two, impossible
at rank two. This uses the full generic multiplicities, not
just the determinant.

## What the charge head permits

The scalar and S multiplicities are both three. The scalar constant
has square zero, so at least two scalar vectors are in its kernel
and therefore in the socle by VECTOR615. Their depths are at least
nine by exterior freeness. The kernel of f0* on scalar functionals
has dimension at least two as well. Since the entire scalar space
has dimension three, that kernel cannot annihilate both deep vectors.
Thus it contains a functional of primitive leading depth 11 or 13.

The multiplicities of 1408 and 4224 are both three. On 1408 the
constant has square zero: the [three-letter injection](PAIR-GATE.md)
from scalar functionals is an isomorphism of multiplicity spaces
and intertwines f0*. Yet the square is nonzero somewhere by 444.
As f0 commutes with all charges and lifted heads generate, its
square must be nonzero on a lifted **4224 head**. With only three
copies this leaves nullity one in the dual, already used by the
depth-zero head functional. But the high primitive scalar functional
just found gives a second 4224 in that kernel at positive depth,
by [the five-slot computation](ONE-SCALAR.md). Contradiction.

## Remaining rows

By [the sieve](ten_sieve.log), 616 fails pair counts or the
isolated-axis test, 617 fails pair counts or FIVE-SLOT, 623 fails
pair counts. At 626 the first fails pair counts, the second has
one scalar with m(V)=m(S), the third one scalar and one 330.
For the last two both head counts are two, violating VECTOR615.
There is no other survivor below 627. This is not an existence test.
