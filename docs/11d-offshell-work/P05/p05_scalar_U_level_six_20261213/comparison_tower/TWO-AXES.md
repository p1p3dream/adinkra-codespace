# Height 16: separating fifth-layer images by two coordinates

These are necessary conditions for [strict free deletion](FREE-DELETION.md).
Use the notation of [FIFTH-WALL](FIFTH-WALL.md), including its
**exact W0 through W3**. Write A_k for Alt^k S, V for the nine-vector,
G_i for Alt^i V, and S,Z,W for 1111,3111,3311. The formulas here
do not apply to an arbitrary enlargement of W3. All comparisons
take place at the origin, without assuming an engineering grading.

## Spinors

We have raw11(S) >= 2 raw12(1). Indeed W4 has a=raw12(1)+1
scalars, and W5 has raw11(S)+8 spinors, by the same parent
conversion as in [FREE-62185](FREE-62185.md). There are four
copies from each of A2 times A3 and its reverse at positive
depths 2 and 3, and one from S times the dual pure G4 at
depth 4. The dual fourth image is full: use the four ray tests
cited in FIFTH-WALL on the dual, and the length-thirteen wedge
test for G4. If forward G4 is present depth 1 gives a tenth.

If it is absent, use the same section y:S -> W1 as in FIFTH-WALL
with Y(a)y(s)=(a,s)t, t the scalar top. Put

    R(g,s) = X(g)y(s),    g in G4 inside A4.

Then Y kills R and E_j R reads, up to a common sign and scale,
X(interior(gamma_j s)g)t. This is nonzero on S: the
[axis reader](ten_es14.rs) inserts gamma wedge four times
starting on (mask 15, scalar); [axis 8](ten_es14.log) at
exterior mask 6272 reads -11520.

The a-2 paired scalar spares of FREE-62185 add a-2 spinors to
X W4 and a-2 to its annihilator. For clarity, X W3 and D W3*
use exactly two scalar copies each, perfectly paired by the
two middle paths. Thus the spare subspaces ker Y and ker X^t
pair perfectly. A forward scalar spare killed by X(q) at a real
unit q would be in X(q)W3 by the differentiated square, impossible.
The dual statement uses the transposed opposite square. Their
images are in ker Y and Ann(X W4), respectively. E kills each
forward spare z since E z lies in ker Y on W2, namely A2, which
contains no vector. Hence E also kills X z, unlike R. This
proves the claim by 10+2(a-2) and excludes [63281](ten_wall63281.log).

## Two tests with a missing fourth image

Now fix raw12(G3,G4)=(4,5), hence actual (8,9). As in FIFTH-WALL
the nine G4 copies already needed in W4 rule out forward pure
G4. We prove two implications:

* raw12(G2)=4 implies raw11(W)>=13, excluding
  [63337](ten_wall63337.log) and [63450](ten_wall63450.log).
* raw12(V)=1 implies raw11(Z)>=11, excluding
  [63372](ten_wall63372.log).

The actual counts at W5 add 12 to raw11(W) and 14 to raw11(Z)
by FIFTH-WALL and [SPARE-TRACE](SPARE-TRACE.md). In each case
suppose the count is at most 24. Call the tested type T.
The positive depths 1,2,3,4 in X W4 give **3,7,7,4**.
The outside paths for W are 4200,4222,4400 and for Z they
are 4000,4200,4222, with G4 added only on the dual fourth
side. For the ordered products (Z,G2),(Z,G3),(W,G2),(W,G3)
the [middle counts](ten_zwproducts.log) are respectively
1,2,2,2 for W and 2,2,1,2 for Z by [Weyl extraction](ten_zwproducts.rs).
R gives a 22nd in X W4, as its E reading below is nonzero.
All 21 positive depths are independent modulo ker Y.

Use spare species (i,3) with i=2 for W or i=1 for Z. The
actual W4 counts in V,G2,G3 are raw12 plus 4,3,4 respectively.
In these three types X W3 and D W3* each use exactly 4,6,7
respectively and pair perfectly there. To see this, take depth
sections spanning W3. Applying X gives at most the depth 1,2,3
products A3 x S, A2 x A2, S x A3, since A4 lacks these types.
They give (1,2,1), (2,2,2), (2,3,2) respectively by the
[layer table](ten_profile62185.log). Pairing with opposite
sections is block triangular: more D letters than the forward
depth kills, and at equal depth moving all Y through X gives
the two perfect exterior pairings. Thus there is a single
paired spare of each selected species in ker Y and ker X^t.
Write z_j and z'_j for these equivariant copies.

In Ann(X W4) at T there are at most two copies. There are three
maps into it: D on S times each z'_j at T, and D on S times
the pure dual G4 at T. The first two annihilate by X^t z'_j=0
and anticommutation. The last is pure D^5 and annihilates by
height. It is nonzero by FIFTH-WALL for W and SPARE-TRACE for Z.
Hence there is a relation of the three maps.

## Applying the raises before reading the head

Apply E* to that relation on an actual T input in each product,
not to a projected output of a different type. The commutator
with D is of X^t type and vanishes here, including on all pure
D descendants. The pure term is therefore killed. On each spare
E* z'_j belongs to ker X^t on W2* since the opposite commutator
vanishes by height. This kernel is the dual A2. The only possible
couplings with the raising vector are wedge from V to G2, wedge
from G2 to G3 and contraction from G3 to G2. They have one
coefficient per species. The same holds for E z_j into forward
A2 since [E,Y]=0. Also E X z_j = X E z_j, since Y z_j=0.

Here are two coordinates for each comparison. In the **forward**
frame the columns are E R and the two possible X E z_j shapes,
all in the same A3. The last two columns also compute the D E*
shapes in the dual exterior model, up to separate nonzero
normalizations. No identification of a nonzero unknown coefficient
across the two sides is required.

    T  axis   mask        R      i       3
    W   4     18560     208      0      -8
        8     34944      16     -6       4
    Z   1     34944    -480     -2      -8
        4      6272     240      0      16

[W reader](ten_wtrio.rs), [rows](ten_wtrio.log);
[Z reader](ten_ztrio.rs), [rows](ten_ztrio.log).
Use the gamma wedge embeddings from mask 15 with form 01 for
W or 0 for Z, as in FIFTH-WALL. Convert a two-form or three-form
to a bivector by the signed Clifford product with complement
pairing, and wedge the remaining spinor into it. For contraction
against a null axis remove its mate with coefficient one, and
for axis 8 remove 8 with coefficient two, i.e. twice the metric.
The R column uses the three pair partitions as in FIFTH-WALL.

The last two columns are independent in either table. Thus
every spare participating in the relation has E* z'_j=0.
Each is now a length-nine reading on the 3111 and 3333 heads
by [SEVEN-D1](SEVEN-D1.md). As in FIFTH-WALL include the
fixed four-slot tensor for D^4 t* at 3111 only. The two
[occupied](ten_m92exact.rs) [tests](ten_z91.rs) impose
the simple raises, restrict the G4 component to this direction,
delete a letter with exterior sign, project at source degree k
by the other EC roots (k-h)(10-k-h), then contract excess
form axes to degree 2 or 1. Each coupling may absorb its own
nonzero scalar. At axis 0123 the
specified G4 column is nonzero on the 3111 head. The readers
solve for a lift with that component and check that the remaining
basis vectors have zero G4 part, so no other variables are lost.
As in FIFTH-WALL the specified direction reduces nontrivially,
and a primitive integral solution must reduce into this space.

* For Z the [ranks](ten_z91.log) are 14/14 and 6/6 modulo
  65521. Hence all three maps are independent by injectivity
  of the joint head pullback, impossible.
* For W the [nullities](ten_m92exact.log) are one each on 17
  and 8 columns. The code lifts the lines and checks the simple
  raises and occupied equations again over the integers.
  Nonzero entry counts on G2,G3,G4 are (1112,2132,0) and
  (48,88,0). Hence any relation uses both spares and **no**
  pure term. Indeed the pure direction reads nontrivially on
  some 3111 copy, and each participating spare reads somewhere;
  zeros on individual head copies cause no problem. In particular
  the three maps have rank exactly two.

In the W case there is now no further room in X W4: the W
images of the two forward spares, killed by Y, must each be
multiples of R. Each possible E column is independent of the
R column in the first table, so both images are zero. Pair
these literal forward kernels with the dual relation on the
same two spares by the differentiated mixed bracket. The
spare pairings are perfect and the 3311 loop is nonzero on
each species by [PF-LOOP](PF-LOOP.md). Both coefficients of
the dual relation must vanish, a contradiction.

This proof does not assume independence of R from arbitrary
spares on S, nor that the derivative of a vanished vertex
four-form vanishes.EOF