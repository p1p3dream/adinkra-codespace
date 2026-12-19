# A size floor for a free deletion, not for its retained kernel

Use the assumptions and notation of [TEN-SPACE](TEN-SPACE.md).
A nonzero graded strict Spin(11)-covariant quotient C of N that is
free at the momentum origin satisfies

    rank_T C >= 165 · 65536 = 10,813,440.

No upper bound on the differential weight is assumed. At equality
the generic multiplicity character must be the Spin(10) restriction
of the three-form. This identifies a necessary character, **not**
a three-form field, a quotient map, or an example.

## Generic character screen

At a non-null momentum all charges generate a matrix algebra of
degree 65536. Under its connected Spin(10) stabilizer the simple F
is the exterior algebra on one half spinor (the semisimple action
has no character twist). Thus C has character F tensor X there.
Freeness transports the restricted character of M to this one
as in [SCALAR-JET](SCALAR-JET.md). In particular F X extends to an
**effective** Spin(11) character. F is unchanged by the D5 diagram
involution since exterior powers of a half spinor and of its dual
have equal total character. Therefore X is also invariant, by
cancellation in the torus character domain.

Put D=dim X. Through D=165, all available irreducible packages are
the scalar, vector, both spinors paired, two-form, traceless
symmetric square and three-form, of dimensions 1,10,32,45,54,120.
For explicit completeness use Dynkin labels: dimensions grow
strictly on adding any fundamental label by the Weyl formula.
The fourth and fifth fundamental types are paired. Their doubles
cost 252 as a pair, their sum costs 210; adding a vector to one
costs 288 as a pair. Twice the vector gives 54 and three times
gives 210. The smallest other mixed label already costs more than
165 (checked independently by the label search below).

[Reader](ten_rank.rs) constructs F by all subsets of the sixteen
odd spin masks, computes F times each package by signed Weyl fold
and inverts interlacing by subtracting from the greatest weight
downwards. For an outer pair the coefficient of its nonnegative
representative is used once and both signs are subtracted. The
resulting six columns test every nonnegative inventory by ordinary
integer addition, without an upper cap from N. Of 7373 inventories
only [four pass](ten_rank.log):

    D      X multiplicities in the order above     M: 1408 4224 28314 17160
    120             1 2 0 1 1 0                       0    0     0     1
    121             2 2 0 1 1 0                       0    1     0     2
    132             3 3 0 1 1 0                       0    1     0     2
    165             0 0 0 1 0 1                       1    1     1     2

The 120 line has no possible head. This part alone, through the
121 floor, does not require a homogeneous grading: a quotient of
the vertex module still has a nonzero charge head by nilpotence.

## The two small survivors

For either 121 or 132 the head is just 4224. By the ten-space
decomposition, with g_1 and h_1 nonnegative,

    dim M1 = 10c + g_1 + 220 h_1,
    64D >= c + g_1 + 110 h_1,

so 42240 <= dim M1 <= 8c + 128D <= 50688. The allowed constituents
of S tensor 4224 have dimensions 462,4290,17160,37752,47190,28314
once each by the [spinor shifts](head_ten.log). The last is absent
even from M.

In fact 17160 is required. At a smooth charge z take the nonzero
projection of z³ to the head. Its image by Q_z is nonzero by
TEN-SPACE. This value is obtained from z^4 by an equivariant map,
and lies at height four. On that top slice the fourth symmetric
power of the eight has Spin(7) types harmonic degrees 4,2,0 with
doubled weights 444,222,000 (successive traces; dimensions 294,35,1
exhaust 330). For an output in S tensor 4224, height four requires
the first two coordinates 44. Its remaining coordinates must be
one of those three types, by taking the Levi top as in TEN-SPACE.
Only 44444 and 44222 occur in the tensor product, and the first
has already been ruled out. This forces 44222 = 17160.

But with this constituent the first three slots total only 21912,
while adding even 37752 reaches 54912. Neither fits the interval.
At D=165 the only surviving package is 45+120, as claimed.
The floor concerns the module **removed** by a putative free
quotient. It neither proves irreducibility nor excludes a different
gauge resolution or a nonfree deletion.

## Short arithmetic certificate

[Audit](ten_rank_audit.rs) walks the five D5 Dynkin labels, pruning
only when even the individual dimension exceeds 165, then prices
from the earlier [even half-spinor fold](c1_prices.rs). In contrast
the first reader uses the odd half. [Five rows suffice](ten_rank_audit.log).
Write a,b,r,d,e,f in package order. Nonnegativity of the B5 types
51111, 44000, 66000, (10,0,0,0,0), 44440 requires

    -a+b-r-d+e+f >= 0,    a-2b+d+2e >= 0,
    d-e-f >= 0,           b-d-e+f >= 0,    -r-d+e+f >= 0.

Thus r=0, d=e+f, 2e <= b <= 3e+f and 2b-3e-f <= a <= b.
The cost is a+10b+99e+165f. Up to 165 a nonzero choice has
either f=1 alone apart from d, or e=1, f=0 with (b,a) equal to
(2,1), (2,2) or (3,3). This recovers the four rows without a search.
