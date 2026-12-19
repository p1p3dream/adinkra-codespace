# A necessary bound independent of the choice of generators

Under the local hypotheses below **the total generic field rank is at least
650 × 65536 = 42,598,400**. This counts both parities after gauge but before
equations. Of 110 character candidates below multiplicity 660, only the two
at 650 and 651 remain in this test. They are not constructions. [The next jet test](BRIDGE.md) excludes both.
[The bound 660](TWO-SIGNS.md) still applies with its additional head and
stability assumptions.

## What is required

Use [the component setup](../COMPONENTS.md): characteristic zero, algebraic
Spin(11) covariance after complexification, a finite module M over the
momentum ring localized at zero, positive generic rank. Require strict
translation brackets on M itself, the quotient by the actual incoming
gauge image. Require Tor with the residue field in positive degrees
11+55+32, 11, 1, then zero, with the usual spin types. Require the ordinary
583 = 1+65+165+32+320 as a spin subspace at zero. There is **no condition
on the types or number of generators**, and that subspace need not be
charge stable. No action or free field quotient is assumed.

These are restrictions, especially on the gauge resolution and the origin.
They are not consequences of seeing 256 waves at nonzero null momentum.
The matched-image defect 329273 is not a field or cohomology count here.

## The two ends

Use doubled first weights. Write W for the origin fibre, D for the origin
charges, X and Y for its lowering and raising halves. Both labels transform
as the 16-dimensional spinor V of transverse Spin(9). At zero all charges
anticommute. For a fixed unit label q in either half and first weights
of absolute value greater than 4,

    D(q) F(q) + F(q) D(q) = 1.

Indeed lift the charges to the minimal free cover. Normalize the matching
null momentum direction by Q(q)^2=t; the vector bracket on the half is
the nondegenerate spinor form times that null component. Differentiate
the lifted square. Its defect factors through the first relation map,
zero at the origin. The linear part has output of absolute weight at most
4 by Tor1 and the vector momentum. Keep the weight-preserving component
of the identity: F has weight opposite to D. This proves the claim on
high weights and on their ordinary transposes. It uses no flatness along
the line. In particular for fixed q every high-weight cycle is a boundary.
For the transposed calculation one may use (W_h)* indexed by the original
h with X replaced by the transpose of Y, interchanging raising and lowering.
This is a statement about a transposed complex, not an invariant pairing.

Write m for the top height. At W_m, X(q) is injective. In W_(m-1) put
L = span X(V)W_m. On the dual side put R = span Y(V)^t(W_m)*.
They annihilate each other since Y kills W_m. The same argument at length
two gives the following useful **three contributions** at height m-2:

1. L2 = span XX W_m, killed by all Y.
2. R2 = span Y^t Y^t (W_m)*, annihilating every X W_(m-1).
3. The rank on each spin type of the mixed map from V tensor W_(m-1)
   into Hom(V,W_(m-1)), given by y ↦ Y(y)X(x)w = -X(x)Y(y)w.

Their multiplicities add as a lower bound: the mixed map factors through
the image of X in the annihilator of R2, and kills the subspace L2 there.
Explicitly evaluate Y jointly, with image R* in V tensor W_m. Swap the
two label factors and project the inner pair onto L. The overall minus
does not affect the rank.

## Inventory and small faces

Use the saved unrestricted Euler-character boxes in [census.rs](census.rs).
The positivity test is lift(S N) - 65 - 165 - 320 + 55 ≥ 0, where S is
the massive Clifford simple and N its outer-invariant Spin(10) multiplicity.
No head cut is used. The first two S faces are 1,V at 8,7 and the third
is exterior square V = 36+84 at 6: complement the occupied positive
half-spin weights and count holes or new factors. Read all faces on the
common transverse torus. The correction terms are below the heights used.
The package order is 1,10,32,45,54,120,210-form,210-symmetric,252,288,320.
The 32 and 288 include both chiralities; write n_i for zero-based counts.
[Reconciliation](census.log) checks all 110 distinct vectors and the
109 higher-box peaks against the saved spin characters. First weight
8 or higher on N already costs at least 660 by the [tail bound](../../first_slice/tail.log).

* At m=14, W_m is a singlet space of dimension a=n_7, and W_(m-1)=aV.
  Each of L,R needs aV by injectivity on each singlet line. Impossible.
* At m=12 put a=n_4-n_10, b=n_10, c=n_9. The top is a singlets plus
  b vectors 9, followed by (a+b+c)V + b·128. In particular the Spin(10)
  hook 320 gives the transverse **8 = 9-1** on the torus at height 4,
  not an extra 9. With b=1, c=0 and a≤1, BOTH sides need the unique 128.
  Otherwise the vector component lands in a single copy Z(V) by
  X(q)x = Z(gamma(x)q). Then X(q)Z(gamma(x)q)=0. Applying any functional
  gives qᵀ H gamma(x) q=0. All H gamma_i are skew, so H commutes with
  all gamma_i gamma_j and is scalar, hence zero. Thus all 16 vectors
  in Z(V) are cycles, too many for the top of dimension ≤10.
* With b=0, injectivity requires a≤c. The remaining cases have a=c=1,
  so W_(m-1)=2V. Each two-letter image must include BOTH 36 and 84.
  If either is missing, wedging that missing summand of exterior square V
  with V fills exterior cube V. [Literal matrices](cubes.log) have ranks
  560/560 in both cases modulo 65521, and also check the vector polarization.
  Hence all length-three words vanish. The two-letter image would consist
  of cycles, of dimension at most 32, but has dimension at least 16-1 by
  exactness on L. Neither 36 nor 84 fits. The mixed map is the full swap
  on V tensor V and needs a third 84. There are only two: one from the
  simple's second descent, one from V tensor V, and none from N at height
  2 (only 1,8,28 possible on Spin(8), since n_6=n_8=0 in these cases).

## Spinor faces at m=11

Here W_m=cV, c=1 or 2. Decompose V tensor V into Clifford grades 0..4,
dimensions 1,9,36,84,126. At height 10 take c copies of these grades plus

    n_1 · 1 + n_3 · (9-1) + n_5 · (36-9+1).

This follows by restricting the 10, 45 and 120 to their top 1,8,28.
The absent packages were checked in the census.

For **every line** in the top multiplicity space, X must hit at least two
of grades 2,3,4. Otherwise two of those grades are killed. Wedge the
corresponding relations sum_j (g e_j) tensor e_j with arbitrary spinors,
for g the ordered monomials of the killed grades. All three resulting
matrices have rank 1920/1920 on exterior square V tensor V at 32003
([full calculation](two_words.log)). Thus that line's entire first image
is killed by X. Its dimension must lie between 16 and 16c by injectivity
and exactness. Grades 0 and 1 together are too small; any higher grade
is too large. The same holds on the transpose side.

For c=1 this excludes n_5=0 immediately. For n_5=1 the two sides must
use large grades 2,3 and 2,4 in some order. Each two-letter image then
requires a 432. Here is the detailed spin check.

Write T_j for the gamma-traceless j-form spinor, dimensions 16,128,432,
768 for j=0..3. V tensor grade r contains each T_j once for 0≤j≤r,
by the minuscule spinor rule. In three spinors, swap the outer two labels,
leaving the top spinor last. Two-word covectors are in the negative
eigenspace, with coefficients zero on any missing inner grade. For j=1
that eigenspace has dimension two; deleting grade 3 or 4 leaves at most
one copy. For j=3 it has dimension one with both coordinates nonzero, so
none survives; j=4 is absent by antisymmetry. To see why T_2 is necessary,
fix a unit q and its Spin(7) stabilizer. V restricts to 1+7+8 and 9 to
1+8 (the Spin(8) triality embedding). Both 36 and 84 contain a 21;
126 contains none, but has a 27. On the 2,3 side the two 21s survive
X(q) since the kernel is V. T_0 has none and T_1=8 tensor (1+7+8)
has just one. On the 2,4 side neither T_0 nor T_1 has the required 27.
These statements follow by taking exterior powers of 1+8, with
exterior square 8=7+21, cube 8=8+48 and fourth power 8=1+7+27+35.

For the mixed 432 the grade 2,3 by 2,4 swap submatrix has determinant
10485760 in unnormalized coordinates. Thus at least four copies of 432
are needed. Height 9 has only three: two from (36+84) tensor V, one
from V tensor N_2, and none from N_1. The 288 is (10-1) tensor 32
and at height 1 gives only 128. This eliminates ten more inventories.
**The argument does not discard the n_5=2 cases**, which have a fourth
432. Their masses are 650,651.

[Flip calculation](flip.log) and [second frame](flip_check.log):
take the highest spinor killed by gamma_(2i)+i gamma_(2i+1). Wedge
the first j corresponding isotropic axes, then fill out to grade r by
exterior Clifford multiplication on the spinor. Insert the resulting
form coefficients using ordered gamma monomials on the inner pair.
These nonzero highest vectors exhaust the multiplicity by the rule above.
The programs compute their diagonal Gram D and swap Gram F directly,
check F D^(-1) F = D, both eigenspace ranks, and coordinate restrictions
using minors of D-F. The alternate spinor normalization doubles both
Grams and quadruples the mixed two-row determinant.

## The two-copy boundary without a generator restriction

For c=2, each of grades 2,3,4 has two slots at height 10. On either side
the three multiplicity maps must have any two kernels disjoint by the
line test. Their ranks sum to at least three. Since the two sides together
have at most six slots, all six maps have rank one and the three kernel
lines on each side are pairwise distinct. Choose the two top coordinates
so the three killed directions are (0,1),(1,0),(1,-1) respectively.
This uses projectivity of an ordered triple, not a choice of integral
lattice. No assumption is made about grades 0,1.

Let l_k be the dimension spanned by k successive X on the top.
Then l_1≥246, l_2≥246-32=214. Also l_3≤231 by wedging the three known
families of relations. On the fixed-q cycles of L2, every preimage in
W10 under X(q) belongs to the annihilator of R: apply Y(y), anticommute
and use injectivity at the top. The dimension of this annihilator is
at most 513-246, and the kernel there has dimension 32. Hence

    l_2 - l_3 ≤ 513 - 246 - 32 = 235.

The only types in L2 are at most one each of 16,128,432. Indeed in
the negative swap space for each j=0,1,2, the three coordinates at
grades 2,3,4 are pairwise independent as functionals on a two-plane
(see flip minors). Tensor this plane with the dual of the two-copy
space. Two coordinates must each lie in a specified line, the third
in a third distinct line. The third condition imposes one more
independent equation, leaving dimension one. For j=3 the two
coordinates are proportional and must land in disjoint lines, leaving
zero. Thus 432 is necessary, and if 128 occurs then l_2≥560, impossible
since 560-231>235.

If 128 is absent, the map V tensor grade 1 into L2, for either top copy,
factors through Clifford multiplication. For every spinor z its values
on gamma_i z tensor e_i are therefore independent of i. Impose just
these additional two-letter relations and wedge once. The resulting
three-letter quotient is zero. Now l_2≥432 contradicts l_2≤235.

[Direct calculation](literal.log), [without 128](no128.log) and
[independent block calculation](blocks.log) agree. All 17920 columns
are counted. The second computation uses the XOR of the spinor indices
to partition the signed binary Clifford frame, reverses pivot direction,
uses 65521 instead of 32003 and compares consecutive gamma squares
rather than all with the first. **Do not multiply one block by sixteen**:
the cubic nullities are 7 once, 8 seven times and 21 eight times.
The preliminary 112 estimate failed its literal control; only 231 is
used. All modular ranks are lower bounds from integer matrices; none
of the arguments promotes modular rank loss to a rational kernel.

This is a necessary size bound, not the strict irreducibility decision.
