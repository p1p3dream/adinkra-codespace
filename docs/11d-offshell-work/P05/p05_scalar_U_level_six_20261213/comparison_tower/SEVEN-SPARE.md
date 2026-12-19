# Three transfers beyond the first tree screen

All assertions use the [strict deletion contract](FREE-DELETION.md).
The starting set is the 549 undecided supports of [SEVEN-CHILD](SEVEN-CHILD.md).
No change of gauge category or wave interpretation is made.

## Symmetric top with extra scalar copies

Require the literal ten four-height-24 entries of [FOUR-BRIDGE](FOUR-BRIDGE.md)
with multiplicity t and no others there or above. At three-height
22 require precisely Sym^2 A times (a scalars and t five-vectors V),
with optional Alt^2 A times scalars, and nothing higher. Here
A=3 and S=4 of Spin(5). At 21 suppose Sym^3 A times 16 has t copies
and Sym^3 A times S has a+t+delta. Then **delta >= t**.

As before 70 -> 35 and 84 -> 70 are invertible. These are Spin(6)
names, not physical polarizations. By the extremal-slice rule in
[SEVEN-SUPPORT](SEVEN-SUPPORT.md), the second map gives injectivity
on the symmetric cube times 16. Therefore on the indexed dual the
entire corresponding block is zero (capacity and zero product).
The forward symmetric S kernel K lies in the scalar multiplicities
by the S/16 gamma cross term. The dual S kernel D projects onto at
most a-dim K scalar dimensions by the S loop; dim K+dim D >= a+t-delta.
So D contains at least t-delta pure vector multiplicities. These
dual lines miss the entire symmetric cube. By the [seven-letter
ceiling](FIVE-CORNER.md) their 84 functionals annihilate every
word image M[l] for l>=8. This statement is about the projection
of each image, not a hypothesis that different lengths split.

**The 64 -> 84 block is invertible without tightness of the S slot.**
Otherwise take a dual 84 kernel line. In indexed three-height it is
a symmetric-square vector line missing the hook times 16: the
extreme fourth coordinate 2 plus 1 reaches 3 only through 16, and
the hook projection of b times a^2 for independent a,b is nonzero.
This is the transpose of the 97531 to (10,6,6,2,0) edge, with the
same multiplicity map by the extremal-slice rule. It already misses
the symmetric cube times 16. Thus its first letters of height drop
one factor in the spin variables through gamma_v s, v in V.

Three such letters kill that line. After fixing the A indices
and any final functional, anticommute any letter to the first
position. The resulting multilinear function f(s,u,w,v) factors
in each spin slot and v through Clifford contraction. For fixed w
the first two factorizations require gamma_v A=B gamma_v for all v
using the symplectic self-adjointness of gamma_v. Hence A commutes
with all even Clifford products and is scalar. So f is
Omega(s,gamma_v u)c(w). Choose s,u for which this linear form in v
is nonzero. Its four-dimensional kernel contains a nonnull v since
a totally isotropic subspace has dimension at most two. At this v
the third-slot factorization phi(gamma_v w) forces phi=0 by
invertibility. Thus c=0.

To reach the head from height 22 requires a drop at least 13.
Reorder all letters; raising first kills the top. At most two
unit drops and four triple drops are possible. Only four triple
drops and one unit drop have the required odd length. The four
triple-drop letters have spin factor exterior^4 S, trivial. Acting
first by the unit drop leaves only spin type S. Yet at height nine
the head has first three coordinates 333 and is a quotient of
Sym^3 S, the irreducible 20, never S. This contradicts generation
by the head.

**Why every 20 lies at length at least six in the filtration.**
On stabilizer row 20, exactness and invertible 64 -> 84 force
20 -> 64 by FOUR-BRIDGE. On row 00 use the free exterior doublet
of [the corner proof](six-local/mixed19/DECISION.md) with no triplets.
Its head consists of singlets. Every singlet projection of a letter
image is therefore a projection of a two-letter product on singlets.
Those inputs have length at least four by the height-12 head bound
and largest three distinct letter heights 4,4,2.

For precision, work modulo the sum of M[l] for l>=6, invariant under
the group and preserved by letters. At the highest 20 weight the
only possible shorter length is five. Its universal length-five
source is unchanged: the first two head coordinates must be 3,3,
all five letter coordinates +1,+1. Thus the same 18-column source
and determinant -62208 in FIVE-CORNER apply, independent of a and
delta. The generating word has a zero-four-height letter which
can act last. Only 6, not 64, can supply the preceding length four.
The 6 -> 20 reduced coefficient on the fixed row 00 is nonzero
as an intertwiner (traceless square of a unit vector). The preceding
product-image argument therefore kills this projection in the
quotient. No general surjectivity claim on this single arrow is needed.

Consequently the whole 20 lies in the length-at-least-six filtration.
The invertible path 20 -> 64 -> 84 places the entire 84 at length
at least eight. The ceilinged dual subspace must be zero. This
proves delta>=t. For the weaker 2 delta>=t used first, only rank
t-delta for 64 -> 84 is necessary: transpose the hook injection of
FOUR-BRIDGE on the ceilinged lines; exactness gives rank at least
t-delta for 20 -> 64, with composition rank at least t-2 delta.
The stronger argument above avoids any need to compare this last
lower bound to a positive-dimensional annihilator.

## Spinor second layer

For pure top S^d at first height m=13,15 or 17, require only blades
one step down. If u0=u2, u1+u2=2d and u4=d, the long-spinor
inequality u1+2u2>=4d gives u1=0. Then [SPIN-SWAP](SPIN-SWAP.md)
gives z=u3>=2d and second spinor capacity at least z+2d.
At two steps down the top adds the vector times S by the first
off-Levi lowering, so add d to the spinor count from highest
weights. This does not add a 3311: the vector times S contains
only 1111 and 3111. The first simple-root label is large enough
that the entire one-step off-Levi product occurs.

For m>=15 the TOTAL 3311 count cannot equal z+2d.
The [jet](six-local/jet77/REVIEW.md) and [ideal](six-local/end77/DECISION.md)
arguments require only the stated layers. Substitute t=d and x=z-d.
The forward and dual first images are 023 and 0234, the spare G3
has e=z-2d, and the capacity is 3t+x. The mixed swap contributes
2d, the pure images d and at least d+r, the enlarged spare images
at least e by the G3 to 3311 loop. Equality forces r=0 and equality
of actual and composite kernels. The eigenline relation therefore
kills degree 12 as in that certificate. The last nonzero dual word
would have height at least m-11>3, impossible for the universal
head quotient. No restriction on other second-layer types is used.

## Edge prices at both layers

At the first layer, every common feeder of adjacent vertices counts
toward r_ij by [ADJACENT-BLOCKS](ADJACENT-BLOCKS.md). Use
u_i+u_j>=2r_ij even without a tree. For a pure singlet top d,
the first images use d spinors on each side. On the paired spare
quotients subtract 2d from the first spinor count. Start the second
layer with the highest-weight counts plus d vectors from the top.
Subtract d on each blade for the mixed swap, and another 2d on
each of grades 2 and 3 for the two pure images. The remaining
capacities are nonnegative. On these capacities use the same edge
bound, including loops, counting all common spare feeders. This
uses the literal-kernel lifts in [SIX-SINGLET](SIX-SINGLET.md):
the old two-letter images are removed before pairing compressed
kernels. The mixed composite factors through their enlarged
annihilator quotient, so the costs add. No independent strict
representation on the spare quotient is presumed.

## Receipts

* [Contrast](ten_seven_delta.log) removes 46 by 2 delta>=t.
  [Spare](ten_seven_spare.log) removes 25 by spinor capacity and
  67 by the ideal argument. [Check](ten_seven_spare_check.rs)
  reads the final weight against the stated price directly,
  checks the shape hypotheses on the original rays, and tests
  the ideal equality on the u1=0 face (u1 is nonnegative).
  The first verifier draft assumed only heights 13 and 15;
  two ideal cases have height 17. The corrected verifier checks
  the actual height including 17 and the unique top package.
* [Transfer](ten_seven_transfer.log) removes 100: one by delta>=t,
  23 by adjacency, 76 by singlet costs. The generator wrote all
  411 records before failing a stale terminal count of 657.
  The [development source](ten_seven_transfer.dev.rs) is retained;
  only that count changed. No rows were replayed. The [independent
  verifier](ten_seven_transfer_check.rs) requires an exact bijection
  with the 411 inputs, reads the channel labels, counts common
  feeders by coordinate differences, and checks every certificate
  and reversed-price control on the original rank rays.
* [Exploratory symmetric-16 quotient](ten_cube_sixteen.log) and
  [two-letter slice](ten_bpair.log) do not establish a ceiling
  by themselves. Neither is an input to these cuts.

There are **311 undecided supports**, not 311 strict realizations.
No result of the separate all-pairs job is used.
