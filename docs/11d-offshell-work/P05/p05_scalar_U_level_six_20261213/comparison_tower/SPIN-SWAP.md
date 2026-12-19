# Missing vector, forced second spinor

Use [FREE-DELETION](FREE-DELETION.md), [TOP-FOUR](TOP-FOUR.md)
and the indexed dual convention of [PARENT](../minimal_tower/edge641/PARENT.md).
All heights are doubled first coordinates. This is a necessary
condition without a grading, not an existence test.

## Extending the long spinor test

The conclusion of [SPIN-HOLES](SPIN-HOLES.md), namely injectivity
of the first dual G2 map on spinor copies, holds for m >= 11.
Here is the extra calculation for the short end of this range.
If a spinor copy misses G2, its k-letter dual descendants are
quotients of

    (exterior^k S tensor S) / (exterior^(k-1) S wedge G2).

Only transposed raising letters act: any other letter can be moved
to act first and gives zero. [Highest-weight ranks](ten_spin_degree.rs)
bound this quotient by S at k=8, by the trivial at k=9, and by zero
at k=10. In the [log](ten_spin_degree.log) nonzero remainders
are only upper bounds. The computation uses the exterior model of
the 16 with four creation/annihilation pairs and the parity operator.
Complementary masks have pairing sign (-1)^popcount(mask & 10);
each of the nine operators is self-transpose for that pairing
(moving bit j across the pairing gives the same (-1)^j on both
sides). Commutators inserted with the inverse pairing give G2,
the adjoint, since the spin representation is faithful. For each
dominant weight, take the wedge relations and all simple lowering
images, from weight plus the corresponding simple root, in the
unquotiented tensor. They remove all but highest multiplicities
by complete reducibility. Ranks modulo 65521 only bound ranks
from below. The raising/lowering convention uses occupied = +1.

A last nonzero descendant is killed by all charges, hence belongs
to the dual head. Length <=7 has indexed height at least 4, impossible.
Length 9 is integral, absent in the head. At length 8 the only
possible height is 3, where the two head types 33111 and 33333
have transverse tops 3111 and 3333, neither S. This proves the
claim. In particular the pure-spinor-top inequality
u1 + 2 u2 >= 4t applies here as well.

## A second-layer inequality

Suppose the top is t copies of the spinor S and the first descent is

    2t G0 + 2t G2 + z G3 + t G4,   m >= 11.

Then z >= 2t and **at least z + 2t copies of S occur two heights down**.

Write L,R for forward and indexed dual first images. Both have
full t copies in grades 0 and 2 because grade 1 is missing on the
opposite side and the mixed gamma transfers to it are nonzero.
On the dual a line missing G4 would have only 023, so for its
top spinor v the first action at label v is (v,v)c for a fixed
nonzero scalar-slot vector c. Squaring gives that all lowering
letters kill c. All opposite letters kill it by anticommutation.
This is impossible on the indexed dual at height m-1. Thus R uses
all t G4 slots and L uses none. The forward G3 is full by the
grade-0 implication of [THREE-KERNELS](../compensator/THREE-KERNELS.md);
the dual G3 is full by gamma transfer from the missing forward G4.
Thus L has 023, R has 0234 with t copies each. They annihilate
one another, leaving e=z-2t spare G3 copies.

* The mixed swap from S tensor R* to S tensor L has rank at least
  3t on spinor multiplicities. Project to grades 023 on both
  sides. In the three-spinor tensor the injections of S are
  sum over grade-j blades M of (M v) tensor vec(M). Swapping
  the two letter factors gives the [matrix](ten_spin_swap.log)
  with determinant -2709504. [Direct signed calculation](ten_spin_swap.rs)
  compares with the earlier independent [Gram](../minimal_tower/edge641/flip.log).
  The overall bracket sign does not change rank.
* On the dual, acting on its t G0 slots gives t independent
  second spinors: any kernel on multiplicities would be a
  charge-killed scalar at indexed height m-1: the opposite letters
  already kill the entire first image by anticommutation at the top.
* The spare G3 spaces cost at least e more spinors. Use the paired
  spaces Ann(R)/L and Ann(L)/R. Take lowering on the former
  modulo the two-letter image and transposed raising on the latter
  modulo its two-letter image. A kernel on either side lifts to
  literal zero by adding a contribution from L or R, respectively.
  Pair the transverse differentiated mixed bracket on these lifts.
  In the ordering with raising first, the original raising kills
  Ann(R) and lowering lands from the top in L, killed by Ann(L).
  The other ordering vanishes on the two literal kernels. Thus they
  are orthogonal under the compressed gamma transfer. On S in
  S tensor G3 that transfer is -28/84 times gamma, nonzero
  ([all nine axes](ten_spin_swap.log)). The two kernel dimensions
  sum to at most e, proving the cost.

These costs add. Write W for the second layer, paired perfectly with
its indexed dual, hence also perfectly on S multiplicities. Set
L2 = X(S) Ann(R), R2 = Y(S)^t Ann(L), including both spare pieces
and the dual scalar contribution. For w in Ann(R), Y(b)X(a)w =
-X(a)Y(b)w = 0. For arbitrary w in the first descent, Y(b)X(a)w
lies in L by the same formula, so X(a)w annihilates all R2.
Consequently on spinor multiplicities the **composite** factors as

    S tensor R* -> Ann(R2)/L2 -> S* tensor L.

Here R* is the first descent modulo Ann(R), identified by joint Y
with its image in S* tensor top. By the other ordering -X(a)Y(b)
the composite projected to 023 on both ends is exactly the swap
above times the identity on the same t top copies, up to sign and
invertible normalizations. Thus 3t <= rank(YX) <= dim W - dim L2
- dim R2 on multiplicities. No rank of X before quotienting is
used. The total is at least 3t + t + e = z + 2t.

## Application

In the [layer table](ten_six_layers.log), the remaining supports
starting with 27,15,14 or 77,45,44 have first three multiplicities
t,x,y. Then u1=t+x-y, u2=t-x+y. Nonnegativity and the long spinor
bound force y=x+t, so the displayed hypothesis holds with z=t+x.
The second spinor count is z+t plus the multiplicity of 7 minus
8 for the 27 lists, or plus the multiplicity of 27 minus 28 for
the 77 lists (absent terms count zero). This rules out four 27
lists and the 77 list without 27. The other two 77 lists require
at least t more copies of 27 than 28.

For (27,15,14,8,7,1), every ray of the earlier hook cone has
t+x-y >= 0. Restrict to its zero face as required above. Every
remaining ray has last entry at least 9t, so the same holds on
their cone. This contradicts the incoming cap 8 for index 1
since t is a positive integer. [The verifier](ten_six_verify.rs)
checks all these statements against the six columns, including
the extra 7 not present in the first four lists.
