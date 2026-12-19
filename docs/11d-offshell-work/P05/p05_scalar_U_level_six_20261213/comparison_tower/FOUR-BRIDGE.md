# Six directed transfers forced on the common four-coordinate face

Assume [FREE-DELETION](FREE-DELETION.md) with either surviving
[three-face list](THREE-FACE.md). In the vertex fibre take maximum
sum of the first four doubled coordinates, 24. The following arrows
of the **zero-height** charges have invertible multiplicity matrices:

    20 -> 64 -> 84 -> 70 -> 35,
          64 -> 45 -> 70.

Labels are dimensions for Spin(6), not physical Spin(9) sectors.
An arrow stands for a reduced matrix of a joint action, not an
isomorphism of vector spaces of unequal dimensions. These are
necessary conditions, not a simultaneous construction.

## Spectrum and one forced incoming arrow

The Levi is SL(4) x Spin(3). The [character](ten_four_face.rs) is
[640 dimensions](ten_four_face.log) times t, the common number
of 45 and 44 in the support numbering. All ten entries have that
same multiplicity. The h=0 labels are the 6 times the doublet.
The [graph](ten_four_graph.rs) follows by adding two boxes in distinct
rows and changing the Spin(3) highest weight by one. In particular
the only neighbour of 35 is 70. The indices of 35 are (12,4,4,4,0).

The 35 cannot be a generator for the zero-height charges. Indeed
reorder vertex charge words on the [head](TEN-GATE.md) with negative
heights acting last, then zeros just before them. Negative heights
give nothing at the maximum. Without zeros the first coordinate is
at most 3+8=11: only eight positive-height letters have positive
first coordinate and they anticommute. Independently the [exterior
count](ten_face_heads.rs) on the full head character Sym^3(32)
minus the vector times 32 has [no such type](ten_face_heads.log).
Thus 70 -> 35 is onto on multiplicities, hence invertible.

## Restrictions to a unit six-vector

Fix a unit vector v in the 6. The operator labelled by v times
a highest doublet spinor acts acyclically on this face. Its square
symbol is nonzero: the wedge pairing of two two-forms on four axes
lands in the invariant line, and the Spin(3) symmetric square is
the three-vector. Equivalently use two complementary masks of size
two with the same last bit in the five-mode exterior model. The
returning momentum derivative has height zero and contracts the
complex. Keep Spin(5) fixing v and **undoubled** D3 and B2 indices
in this restriction. [Interlacing](ten_four_graph.log) gives

    B2        Spin(6) types (with Spin(3) highest index)
    22        84(0),70(1),35(0)
    20        20(0),64(1),84(0)
    21        64(1),45(2),84(0),70(1).

On the edges 64 to 84 and 84 to 70, the six-vector intertwiner
at v is nonzero on **both** common B2 types. Here is a short check.
For that intertwiner L(v), apply the five infinitesimal rotations
J_i mixing v with its perpendicular axes. Their negative sum of
squares on Hom acts by 5 on L(v) (the vector Casimir, stabilizer
fixing v). If only one common type r were supported, the diagonal
cross terms J_i L(v) J_i there would vanish: on 84 the stabilizer
branching is multiplicity free, and reflection of the v-axis acts
by scalars there and reverses every J_i. The 84 extends to the
orthogonal group, since its D3 last weight is zero. Thus one would
need c6(source)+c6(target)-2c5(r)=5 on that type. The actual
[values](ten_face_bridge.log) are 15,11 and 17,9. At least one type
must occur since the orbit spans. On 70 to 35 there is only one
common type so it occurs. The same reduced coefficients are nonzero
in reverse, by compact adjoints. [Arithmetic](ten_face_bridge.rs).

On a row with two singlets U,V and one doublet B the acyclic
complex is B -> U+V -> B in increasing doublet weight. Write its
two maps as (C,E) and (A,D), respectively. If C is invertible,
AC+DE=0 implies im A is contained in im D, so D is invertible.
Apply this on 22 with U=35. This proves 84 -> 70.

## Connecting to the first three coordinates

At [height 22 on three coordinates](ten_three_face.log), the
Sym^2 A times five-vector at the top has a unique symmetric
first channel to Sym^3 A times the Spin(5) type 16. Its
highest fourth-coordinate slice reads exactly 84 -> 70:
(10,6,6,2,0) to (11,5,5,3,1). Thus this channel is invertible on
multiplicities. The symmetric sector has zero surplus including
its four-spinor partner. The transverse gamma argument of
THREE-FACE (the two summands are S times the five-vector) says
that its first kernel factors through the common multiplicity.
So the whole symmetric sector is injective and its opposite,
transposed raising, vanishes there. The extra exterior-square
top for package 18 cannot feed the symmetric cube.

Use the transposed lowering action X on indexed duals in the
three-coordinate notation, dualizing A. For independent a,b in A
and any top coefficient d in the five-vector times multiplicities,
X(a,u) kills a^2 d. Differentiating its bracket with X(b,s) in
the a wedge b direction therefore reads Omega(u,s) a^2 d from
X(b,s) a^2 d. In particular this map on s tensor d is injective.
Its SL(3) projection is the hook since the symmetric cube is
killed. Keep the extreme fourth-coordinate slice (indexed vector
coordinate 2 and lowering shift +1, or their dual negatives).
Only the 16 can reach 3. This is the transpose of 64 -> 84,
from (9,7,5,3,1) to (10,6,6,2,0) in the original indexing.
Here b times a^2 has nonzero hook projection, and both extreme
slices are the top four-height pieces of the corresponding
types. Therefore 64 -> 84 has full multiplicity rank t. This
also fixes the orientation on the three-coordinate face.

Now use row 20 of the restriction table with U=84, giving
20 -> 64. Finally take the square from the lower doublet on
64 to the upper doublet on 70 in row 21. The term via 84
is invertible on multiplicities by the two nonvanishing tests.
Only the term through 45 can cancel it, so 64 -> 45 and
45 -> 70 are invertible too. No use of a nonzero square of
the **vertex** action is made: it is the zero square which
forces cancellation. This argument does not determine reverse
arrows, other faces, or larger supports.
