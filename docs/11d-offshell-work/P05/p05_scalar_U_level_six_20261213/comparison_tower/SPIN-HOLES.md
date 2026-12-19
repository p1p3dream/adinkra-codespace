# A long dual spinor needs the two-form

For the [free deletion](FREE-DELETION.md), suppose the highest first
coordinate m is at least 15. Each top transverse Spin(9) spinor S
line on the indexed dual needs a nonzero first projection to G2.
Other top types are allowed in this first assertion. This is a
restriction on all supports.

## Exterior estimate

If that projection is zero, first-letter relations contain all 36
skew two-blades in S tensor S. Let P be **16 times** orthogonal
projection to those blades. In a compact real symmetric Clifford
frame P is the sum of their outer products. A nonzero twelve-letter
image on this top copy would give, by pulling back a functional,
a nonzero tensor in exterior^12 S tensor S killed by P on any
one letter paired with the final spinor. Indeed the relation may
be placed first by anticommutation. Use the Hermitian extension
of the compact inner product for the estimate.

Sum P over the twelve letter slots. On the complementary four
holes this is

    36 I - sum over four slots of P^(transpose on the letter).

This follows on each matrix unit from the dual exterior identity
dLambda^12(E_ij) = delta_ij I - dLambda^4(E_ji) after the volume
identification. The partial trace of P is 36 I since each blade is
orthogonal. Its partial transpose acts on a matrix B by the sum
of M B^t M over the 36 blades M. On blade grades 0 through 4 its
eigenvalues are -36,-20,8,0,4 by commutation signs. Thus the sum
on twelve letters is at least 36-4*8=4 times the identity, impossible
on the proposed tensor. This uses the transpose on one slot, not
the positive projector itself. [Direct check](ten_spin_holes.rs)
verifies every eigenvector entry [here](ten_spin_holes.log).

Raising on this indexed dual kills the top, so a nonzero line with
all length-twelve descendants zero gives a charge-killed last
descendant of indexed height at least m-11>3. This cannot factor
through the available head. Hence the first projection is injective
on spinor multiplicities.

## Consequence for pure spinor tops

For a top of t spinors only, write u1,u2 for multiplicities of G1,G2
one step down. Then

    u1 + 2 u2 >= 4 t.

Indeed let a_i,b_i be forward and transposed kernel dimensions.
The first result gives b2=0; capacity gives a2 >= 2t-u2.
The nonzero mixed gamma transfer from G2 to G1 gives b1<=t-a2,
so a1>=t-u1+a2. The forward G1,G2 kernels are disjoint.
Otherwise a line missing G2 also misses G0 by the
[alternating row](../compensator/THREE-KERNELS.md), leaving
only G3,G4. But the single-label derivative on that top line
requires the constant profile in their span. Evaluating at the
first spinor basis label, the two profiles on three source
coordinates give rows (4,8),(7,7),(0,14). With a constant appended
the determinant is 14, not zero. These profiles are sums of squares
of the corresponding blade entries; multiplicity one allows just one
coefficient per grade even when there are many output copies.
Thus a1+a2<=t, proving the inequality.
