# The first mixed pencil: 4224

In the weight-two [inventory](ORDER2.md) the four doubled types
are 1408, 10240, 4224 and 36960. [Two-row builder](double.rs)
uses the highest-functional construction in [SLICE3520](SLICE3520.md)
for each, with leftmost slot distinguished. It eliminates all
lowering and ideal columns at 65521, lifts the two free anchors
independently and substitutes into every relation over the integers.
The modular rank and two independent integral solutions together
certify multiplicity two. There is no quintic ambiguity on these
types. [Log](double.log) fixes both anchors, normalizations and row
ordering. Coordinates x:y below mean x times row4224_0.tsv plus
y times row4224_1.tsv, not projections normalized by a Casimir.

## Exact result on the grade-18 slice

For the isolated output of this pencil the following **eleven lines**
are impossible for a free image:

    0:1, 1:-64, 1:-40, 1:-4, 1:0, 1:8, 1:20, 1:32, 1:56, 1:128, 5:64.

All other parameters give an injective generic input map on this
slice. This clears this slice only. In particular this is not an
exclusion for a generic pencil member.

Use the three-space of [TOP17160](TOP17160.md). Both input and output
at grade 18 have coefficient top Sym^3 W and the filled positive
theta factor with all twelve zero modes available. The top cubic
monomials are the words in masks 31 and 15, independent since
the quadratic relations have first-four grade at most one.
Write j for the number of 15s. At parity-axis momentum t the six
pairs a=3,5,6,9,10,12 with b=31-a have

    h_a = {c_a,c_b} = -2 t (-1)^popcount(a AND 10)
    p_a = c_a c_b / h_a.

The p_a are commuting idempotents over the ray fraction field.
Let n count their ones. Reading output row j by j successive dual
last-root lowerings divided by j factorial gives the diagonal value

    t [ x(-1440 + 1920j - 480n) + y(180 - 60j - 30n) ].

[Signed reader](resonance.rs) checks all 64 occupations for each j
and both rows [table and singular pairs](resonance.log). The inserted
quartic letter is chosen once per distinct value. A nonzero-grade
pair contributes only if the negative label is on the left, and
then contributes its bracket, since it kills the positive filled
factor. For off-diagonal outputs the two masks complement in the
first four bits only. The bracket vanishes; for nonzero grades that
alone suffices, and for zero grades the ordered coefficients agree
so the two orders cancel. The original diagnostic demanding equal
coefficients even for nonzero grades was too strong and is not used.

## Why a singular line really fails

For any singular pair (j,n) on the list take just that cubic monomial
and one theta letter per orthonormal zero-mode pair (as specified
below): theta_b at n chosen sites
and theta_a at the others. The corresponding c_a or c_b respectively
kills that state, even including wedge, so this is an integral
solution along the parity ray. Restore the ten filled positive
letters throughout.

Rotate to another non-null binary form with a general determinant-one
basis change. In the rotated basis the same formula holds. For
each singular line there is some output index l for which n=6 is
not a zero, as the table verifies. Thus on every solution the l-th
input is killed by the product of all six rotated c_b: in each
allowed occupation at least one p_a is zero, so that c_b kills it.
This identity has polynomial entries and therefore holds integrally.

Here it is essential to use an orthogonal basis of the symmetric
six-space before choosing the theta monomial. In the original mask
coordinates the rotated b mixes b with b XOR 16, not generally a.
The eigenvalue calculation is unchanged: sum p_a
is the normalized contraction of the two binary halves against the
inverse six-form, invariant under this basis change, and the diagonal
formula depends only on that sum. Explicitly use basis vectors of
one half and their form-duals in the second; change the first basis
and the second by inverse transpose. The sum of the six ordered
products is unchanged. In an orthonormal basis the two slots of
each pair have the same six-index. The rotated b derivative now
reads either chosen letter at each site. Thus their product on the
constant term is nonzero. The l-th binary coefficient of the initial
monomial is also nonzero for a general rotation: the orbit of each
nonzero vector spans the irreducible binary cubic. Both open
conditions hold simultaneously. This contradicts the necessary
direction test of TOP17160 for a free image. No second output is
being assumed to vanish on the chosen witness.
