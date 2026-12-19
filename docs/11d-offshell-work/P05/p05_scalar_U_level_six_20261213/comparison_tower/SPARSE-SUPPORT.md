# A free deletion needs at least three transverse types

In the setting of [FREE-DELETION](FREE-DELETION.md), take C nonzero.
At non-null momentum write C as F tensor X, F the 65536-dimensional
Clifford simple. Count each Spin(10) irrep together with its conjugate
as one type, irrespective of multiplicity.

**Theorem.** The support of X contains at least three such types.
For support exactly three, only five lists survive the tests below.
No surviving list is asserted to exist. These are restrictions on
the deleted quotient, not on the 256 physical states.

## Exhaustive support and derivative tests

By [TEN-RANK](TEN-RANK.md) the diagram involution fixes X, since the
vertex character extends and F is invariant. The incoming module at
non-null momentum bounds X by the stabilizer character

    F times Res(1408 + 4224 - 55 - 462 + 32 - 1).

Indeed the theta algebra restricts as two Clifford factors and the
remaining factor multiplies the alternating character of the incoming
resolution. [Independent computation](ten_integer.rs) recovers all
166 conjugate classes and their bounds from this expression, matching
the first count on each bound line of [the table](c1_prices.log).
No other bound field is used. Indices are zero-based in table order.
All coordinates are doubled orthogonal weights.

Each column gives the virtual Spin(11) lift of F times one class.
All 792 resulting multiplicity rows must be nonnegative. Also require

    m(1) <= min(m(S),m(165),m(330),m(1408))
    m(V) <= min(m(S),m(320)),

by generation, [PAIR-GATE](PAIR-GATE.md), and [VECTOR615](VECTOR615.md).
A head type 1408 or 4224 must occur.

For each transverse irrep mu let T(mu) be the centered-number trace
on its multiplicity space. Obtain this by weighting exterior degree
j by j-8 on the creating half, or 8-j on the opposite half. By
[PFAFFIAN606](PFAFFIAN606.md) the vector derivative has one possible
diagonal on any spinorial parent, with eigenvalues proportional to

    P(mu) = product_i (mu_i + (8,6,4,2,0)_i).

Therefore the inverse branching of T/P must vanish on each absent
spinorial parent. This extends to integral parents with positive fifth
coordinate. For them the vector tensor rule still gives one copy:
the negative shift at coordinate five no longer reflects onto the
original label. The Pfaffian is nonzero on the top branch. Parents
with fifth coordinate zero cannot branch to mu with nonzero fifth
coordinate. Set the missing central slice of T/P to zero temporarily:
any change on that slice inverts only to parents with fifth coordinate
zero, by interlacing and triangularity. Discard those parents entirely.
This does not assign a measured value to a missing trace.

[Odd bank](ten_tracebank.rs) checks the ordinary table, the opposite
weight construction and the signed trace normalization. [Even bank](ten_integer.rs)
rebranches away from the central slice. The [odd](ten_tracebank.log)
and [even](ten_integer.log) tables use separate common denominators
1581170716125 and 16605388800. There are 323 and 219 nonzero rows
respectively over all columns.

## Support enumeration

For a proposed support, a negative ordinary coefficient requires a
positive one in the same row. Likewise a nonzero signed coefficient
requires either a positive ordinary coefficient at that parent or an
opposite signed contribution. These are necessary tests only. The
[bitset sieve](ten_sparse.rs) and [direct check](ten_sparse_audit.rs)
agree on the initial spinorial screen:

    types     tested       left
      1          166          0
      2        13695          5
      3       748660         32

See [support list](ten_sparse.log) and [direct ratios](ten_sparse_audit.log).
For four of the five pairs, ordinary rows force the two multiplicities
equal. The following table records the bounding rows (first imposes
first multiplicity at least second, second the converse), then an
absent parent and the scaled trace per common copy.

    ids       lower             upper             absent       trace
    4,3       (10,0,0,0,0)      (10,2,0,0,0)      31111        2620951200
    9,8       (11,1,1,1,1)      (11,3,1,1,1)      77333          34321980
    11,10     (11,3,3,1,1)      (11,3,3,3,1)      31111         -46802700
    30,29     (13,3,1,1,1)      (13,3,3,1,1)      55555         -60843510

[Direct alternant check](ten_cross.rs) uses all 1920 transverse Weyl
terms, the opposite spin weights and adjacent differences instead of
dominant folding. It [confirms](ten_cross.log) zero ordinary and nonzero
weighted coefficients, rejecting a sign reversal and a dropped term.
For the difference rule multiply the D5 Weyl alternant by the five
extra short-root denominator factors to read the B5 numerator. This
takes the alternating sum over the 32 shifts by zero or two in each
coordinate. The signed alternant is divided by P at the shifted
coordinates before the difference.

## The last pair

Let x and y be the multiplicities of 31111 and 11111 (indices 7,1),
each paired with its mirror. Put c=y-x. [Interlacing](ten_pair_axis.log)
gives m(1)=m(165)=m(4224)=c, so c is nonnegative. If c=0 then S is
absent but the signed spinor numerator is 24x, impossible.

If c>0, the axis singlet space has only eigenvalues +7 and -7 for
f(tv)/t, by the [alternant](ten_cross.log). It is semisimple over
the generic field as the centered exterior-degree operator.
Thus f(tv)^2=49t² on that space, an equality of regular matrices
before specialization. All vertex scalars are axis singlets, hence
f0² kills them. The [eleven-slot bound](ELEVEN-SLOT.md) now requires
c=m(4224) >= 2c, a contradiction. This finishes the proof for pairs.

## The next open supports

[Exact clipping](ten_cones.rs) intersects the nonnegative simplex on
each surviving support with the ordinary inequalities. Whenever a
parent is absent on the entire remaining cone, impose its signed
trace equality. Repeat to stability, dropping supports that lose a
required coordinate or both heads. Also impose [RETURN661](RETURN661.md)
and [TWO-PACKAGES](TWO-PACKAGES.md) only when their multiplicity
hypotheses hold throughout. The [rays](ten_cones.log) describe
necessary closed cones, not sufficiency on faces.

    ids          paired labels
    7,1,0        31111 11111 00000
    7,3,1        31111 22000 11111
    9,8,7        33311 33111 31111
    27,7,1       51111 31111 11111
    28,27,8      53111 51111 33111

[Separate integer screen](ten_sparse_fit.rs) uses the incoming caps,
odd traces and conditional tests, not the eleven-slot bound. Its
[results](ten_sparse_fit.log) are intermediate counts only. The
[small-type inventory](ten_edge_inventory.log) records the next inputs.
No size search was extended and no physical probe was used.
