# G and the second 4224 anchor: a transverse reduction and 14 controls

Keep the contract of [ENDPOINTS](ENDPOINTS.md). These are
**passing necessary tests**, not an existence or exclusion argument.

## Eliminate the Cartan input before testing D

Restrict to the three momentum coordinates fixed by the first four
torus coordinates as in [GRADE16](GRADE16.md), keeping their doubled
weight w. If the joint image were free, its actual image on this
three-space would be free in every w by that note's generic-rank
argument. At w with first coordinate greater than eight, we can
replace that joint test by just the second 4224 row D on cubic 1408
up to adding a free module. This is not a rule that projected images
of free modules are free.

In fact on the Cartan terms the zero-momentum cohomologies through
ghost two vanish here: H0 is constant, H1 ends in total degree four
by [SATURATION](SATURATION.md), and H2 has doubled first weight at
most seven by [CARTAN-MOVING](CARTAN-MOVING.md). Hence through the
incoming D2 the complex splits on this slice by successive unit
minors over the local ring. Modulo these split boundaries, the
Cartan cubic has generically injective outgoing G: its only generic
cohomology is two copies of the charge spin module by
[SCALAR-JET](SCALAR-JET.md), with absolute doubled first weight at
most eight. It suffices to test on the non-null parity axis, since
injectivity at a point there gives a nonzero minor. Consequently
ker G on the Cartan cubic is exactly the split incoming image
and im G is free in this weight.

Projection of the joint image onto this free im G splits over the
three-variable ring. To compute its kernel, subtract an ordinary
D2 boundary lifting the Cartan boundary just found. Such lifts exist
by coefficient surjectivity; D kills them by the actual D3 D2
identity. The remaining cubic lies in 1408, and conversely this
entire cubic slot is killed by G. This proves the reduction.

## Exact tests, with no rank conclusion below the window

On cubic 1408 use all spinor multiples of the bivectors generated
from the [highest bivector](CARTAN-COORDINATES.md). They span it:
the nonzero highest 1408 occurs this way and 4224 does not occur
in spinor times bivector. Polynomial ideal directions need not
be eliminated. For first coordinate 18, theta differs from the
filled odd-mask vacuum in one place, and the coefficient must have
first coordinate three. For 17 it differs in zero or two places.
Thus keep coefficient weights three and, for 17, also one.
Use dual descents from [row 1](row4224_1.tsv), in the latter case
selecting independent words on the Cartan cube dual with highest
coordinate (31,31,31). This is legitimate because the two cyclic
highest lines have the same highest weight. The spanning dimensions
are 672 and 2112. Insert each quartic letter once per distinct value;
the inserted letter acts first. The remaining three fixed torus
coordinates may be sorted and made nonnegative by rotation.

* [18](high18.rs) and [17](high17.rs) give [seven](high18.log)
  and [five](high17.log) weights respectively, agreeing at zero
  and two non-null points, including the jet checks.
* [Larger blocks](last17.rs) give [464 at both points and 1028 at
  zero](last17.log). The direct last parity pass stopped at the
  15 million bound. No rank was read from its unfinished reduction.
* [Active split](active17.rs) finishes only the missing block
  (17,1,1,1). At unit parity write j=31-i for odd i, and
  s=-(-1)^popcount(i AND 10). On the filled vacuum the hole at
  i and insertion at j are two independent creation operators of
  the same weight. Their combinations (1,s) and (1,-s) are the
  active and spectator creators. The letter c_i is active creation;
  c_j contracts by (s,1), hence hits the active creator with 2s
  and kills the spectator. Order all spectators last. Since the
  operator has even length, the spectator monomial is unchanged.
  For a fixed spectator subtract its weight **relative to vacuum**
  before constructing the active block. No such change of basis
  at the origin is used.
* [The 29 groups](active17.log) account for 3038 source columns
  and give 414 + 2(68 + 3x44 + 3x29 + 20) = 1028. Each active
  elimination stayed within the same cap. The [checker](check_high.rs)
  verifies the CAR signs, all common ranks between the two
  constructions where available, and rejects a wedge sign change
  and a lost factor two [log](check_high.log). It is a reconciliation,
  not independent re-elimination of the 1028 pivots.

Thus the rank at zero equals generic rank on these 14 blocks. A unit
minor makes the restricted image free there. This is local to these
weights on the three-space. The preceding reduction applies more
widely, but the rank equalities do not. Build with optimized Rust
2021 and checked overflow; the partial log is a prefix, not a
successful completion of the capped executable.
