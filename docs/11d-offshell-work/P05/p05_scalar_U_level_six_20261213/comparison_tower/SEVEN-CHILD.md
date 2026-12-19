# Joint losses in the seven-type test

Continue [SEVEN-TREE](SEVEN-TREE.md) in the same characteristic-zero
[strict free deletion problem](FREE-DELETION.md). This tests the
discarded quotient, not the physical wave or an equation pairing.

## The two losses share one budget

At a child j of i in a certified tree, suppose the marked type T
has a nonzero loop at j. The edge price can be replaced by

    u_j - p_cert,

where p_cert counts copies of any set of feeders with certified
nonzero j-loop including T. This choice can be made separately
for each tree step. It does not replace the root price.

Indeed restrict the forward and dual input spaces to these feeders.
Call the restricted kernels K,D (intersections, not projections).
They annihilate for the perfect loop pairing L, block diagonal with
a nonzero scalar times the identity on each multiplicity. Their
dimensions sum to at least 2 p_cert - u_j by capacity. Consequently
Ann_L(D)/K and Ann_L(K)/D pair perfectly in dimension

    p_cert - dim K - dim D <= u_j - p_cert.

The still surviving pure forward and dual spaces W,V are orthogonal
on the marked copies by the root loop. Insert them at j: they
annihilate D and K respectively since they are still in the kernels
at i and the i,j transfer on T is nonzero in both directions.
Changing the nonzero scalar on T from edge to loop does not affect
this assertion. Their images in the two quotients are orthogonal
because W,V were. The ranks of these images are precisely the two
losses at j. Their SUM, not each separately, is bounded by the
displayed dimension. This also works for t=0. No identification of
the other feeder blocks between adjacent channels is required.

## Checkpoints

1. Of 1261 remaining supports, [crowns](ten_seven_crowns.rs)
   identifies 252 exact [corner](FIVE-CORNER.md) cases.
   The [separate check](ten_seven_corner_check.rs) tests the ten
   four-height entries on every rank ray and requires the common
   multiplicity t>0 by a coordinate certificate. At three-height
   22 only the indicated symmetric-square vector and optionally
   an exterior-square scalar occur. The latter (120 cases) cannot
   feed the symmetric cube. The two cube slots have multiplicity t;
   the [bridge](FOUR-BRIDGE.md) and the same universal length-five
   determinant apply without a new rank calculation.
2. [Child prices](ten_seven_child.rs) remove 352 of 1009 using
   the certified graph subset alone. [Independent checks](ten_seven_child_verify.rs)
   decode the 1002 tree choices and check the strict dual sums.
3. [All diagonal blocks](PF-LOOP.md) add full feeder counts. At
   three-height tops of the form A times scalars and five-vectors
   use the [surplus bound](seven-local/THREE-SURPLUS.md) too.
   The slot pairing diag(1,-3/5) is nondegenerate. The two gamma
   eigenplanes are symplectic by self-adjointness, and a nonnull
   perpendicular exists even for null vector input. Injectivity
   of the fixed-label top map follows by differentiating its
   square as in [THREE-FACE](THREE-FACE.md). The shape condition
   is checked on all original rays, not guessed from one solution.
   [Certificates](ten_seven_pf.log) remove 105 by loops and another
   three using surplus. [Check](ten_seven_pf_verify.rs) counts
   feeders by coordinate differences rather than generating shifts.

The two dual verifiers check the inequalities on original rays and
reject coordinate mutations in all 352 and 108 certificates. All
programs here use Rust 2021 with overflow checks. No partial output
of the older all-pairs calculation is used. **549 supports remain**
after this stage. These are not constructions and this is not a
decision of strict off-shell irreducibility modulo gauge.
