# A compulsory symmetric traceless two-tensor

Continue [SEVEN-D1](SEVEN-D1.md). On the seven surviving
height-14 three-form lists of [SEVEN-LEVI](SEVEN-LEVI.md),
the indexed dual two-letter image from the top must contain
H1 = 4000 (the 44 of Spin(9)). This removes **45,44,30,29,28,20,9**
and leaves 20 undecided seven-package supports.

## A restriction on a single pair of occupied slots

Recall the length-eleven pullback f in Alt^11 S tensor G3.
The two high forward projections are full, so f satisfies
the off-Levi V2,V3 slot test. By SEVEN-LEVI its 3333 head
coefficient vanishes. There must be a nonzero highest
coefficient at 3111.

Suppose H1 is missing in the indexed dual two-letter image.
Then projection onto H1 of two occupied letters paired with
the G3 index vanishes. Indeed the two letters may be placed
first on the indexed top by anticommutation. A map killing
that whole isotype gives zero on it after any further
applications of later letters, simply by composition. Equivalently
pair the remaining nine alternating slots arbitrarily and
transpose using the invariant forms.

Explicitly, for spinors r,s and a triple T test

    (s, gamma(v wedge i_v T) r)

at each of eight null axes v in the exterior frame. It is
quadratic in v, with the scalar trace invisible on the null
cone. Hence only H1 can contribute. The gamma is the
antisymmetrized triple, skew for the symmetric spin pairing.
A dual-axis contraction deletes the mate of v with the exterior
sign; putting v back into the surviving pair gives zero if v
is repeated. In the eleven-mask the sign is deletion of the
first spin slot followed by deletion of the second in the
shortened mask. Complementary spin masks pair with sign
(-1)^popcount(mask & 10).

## Finite checks

The [first test](ten_dual45.rs) over 65521 leaves at most one
3111 coefficient after these pair equations. A deficit alone
is not a proof that a solution exists. In [the joint test](ten_h1_45_f.rs)
over 1009 the four simple raises leave seven of 1552 variables.
The pair equations leave one. At twelve-mask 12286 the missing
V2,V3 requirement from SEVEN-LEVI kills the last possibility.
This is the original creation on bit zero and the same
(LC-21)(LC-12) projection, not a second pair condition.
The [reverse test](ten_h1_reverse.rs) over 65537 instead
sums all six signed Clifford products, uses the other order
of the two occupied letters, reverses pivots and uses just
that twelve-mask for the slot condition. Its
[rank](ten_h1_reverse.log) is also 1552. Both are full-column
lower bounds in characteristic zero. Only the H1 tests enter
this decision.

## Counting the available 44

By [the column check](ten_h1_cap.rs) its capacity is

    x44 + x30 - x29 + x28 - x20 + x19 - x18.

These are highest-type coefficients at height twelve.
The single height-14 G3 descends there by vector times G3,
which contains no 44. From the low tight pair and the top
bound x44=x45=1 and x29=x28+x30. Thus **x19 >= x20+x18**.
On the cut list only x20 of these three is present, impossible.
[Remaining list](ten_h1_cap.log). This is a necessary condition
on the free discarded quotient. It does not identify a physical
graviton at this height or assert off-shell irreducibility.
