# Height 16: spinors at 13 and the fifth exterior power

Use [FIFTH-WALL](FIFTH-WALL.md) with its exact layers
W0=1, W1=2S, W2=1+V+3G2+3G3+G4. Here G_i=Alt^i V,
V=9, S=16, A_i=Alt^i S. First allow **arbitrary W3**.
Write X,Y for the lowering and raising letters and D=Y^t.
All arguments use the indexed transpose, not a kinetic pairing.

## Spinor spares

At W3 the four S copies from depths one and two in the
two-copy exterior count already lie in X W2 and pair
perfectly with the corresponding four in D W2*. Indeed
the first image of each top and both second exterior images
are full, and W2 consists of their two pure parts and the
middle S times S. The two opposite depth sections pair on
the diagonal by moving all Y past X and using the top
pairings, with zero on the side requiring more raisings than
available. There is no S in A3. Thus X W2 and D W2* have
exactly four S each, and the S parts of ker Y and ker X^t
pair perfectly, of dimension a=raw13(S)-2 on multiplicities
(the two S at 15 supply two parents). Call them z,z' spares.

At W4 the three positive depths 1,2,3 give the following
independent copies in X^2 W2, detected by Y with labels retained:

    type       G0  G1  G2  G4
    S x A3      0   1   2   2
    A2 x A2     2   2   2   4
    A3 x S      0   1   2   2

See the [product table](ten_profile63594.log). Here the two
border counts use A3=Z+W on both sides. These **lower**
counts do not require W3 to be exhausted. X z is in ker Y.
D z' annihilates X W3 since X^t z'=0 and Y X=-X Y.
The dual pure D^4 also annihilates X W3 (commute X to the
top dual). Thus forward gains modulo the positive depths
and dual gains in this annihilator add.

Let r be the G2 rank of X on the spares and K its kernel.
The dual G2 rank on the spares is a by [SPINOR13](SPINOR13.md).
So W4 has at least 6+a+r copies of G2. A literal D miss at
G1 is orthogonal to K by the mixed derivative: the opposite
letters kill the spares already and the G1-G2 edge on S is
nonzero by [ADJACENT-BLOCKS](ADJACENT-BLOCKS.md). The D rank
at G1 is at least a-r.

Each nonzero line of K needs **both G1 and G4** forward.
For the three-grade minimum project the return H(v)X(v)z
onto the line along X W2. The discarded X(v)H(v)z lies in
X W2, so the three-entry determinant test of
[THREE-KERNELS](../compensator/THREE-KERNELS.md) applies.
If G0 were present project to that image along X^2 W2:
the scalar part there is precisely the two middle paths
(A4 and the borders have no scalar), detected by Y^2, whereas
Y kills X z. In the lower-height bracket evaluated on X(v)z,
the term X(u)H(v)X(v)z equals (v,v)X(u)z modulo X^2 W2,
because X(u)X(v)H(v)z is projected out. Thus the same
alternating remainder must supply the scalar row. Only G2
and G3 enter it, not G1, which is symmetric. On identity and
grade one their columns are (36,20),(84,-28) against (15,-1).
G3 alone is impossible. This excludes G0 and leaves just
1,3,4, all necessary. In particular W4(G1)>=4+2(a-r).

## Four-form gain modulo the dual pure copy

Suppose D of an S spare z' on the **G4 input** equals a
multiple of the pure D^4 top there. Act by E*, transpose of
the opposite root F. The commutators are X^t terms killing
z' and the dual top. Thus D applied to E* z' vanishes on
this input. Since [F,X]=0, E* z' takes values in ker X^t
on W1*, just D of the scalar top. Its only possible shape is
c D(gamma_j s) on vector axis j. Pairing a four-blade with
a gamma on one of its axes gives a nonzero grade-three skew
part, seen by D^2 on the top, injective on A2. Therefore c=0.

Now [SEVEN-D1](SEVEN-D1.md) applies with the length changed
to ten: only the highest readings on 3111 and 3333 can occur.
Use the [slot reader](ten_s10exact.rs). For the length-ten
exterior mask and the spin index keep **all** columns at each
head weight. Impose simple raises and test just the 2222
pair (15,15), deleting the occupied letter with exterior sign.
Allow the additional pure coefficient from the length-thirteen
line at 3111, with the four-blade contraction of FIFTH-WALL.
No such column exists at 3333. The pure line is normalized
by a unit free coordinate modulo 65521, which suffices for
a rank lower bound. The [ranks](ten_s10exact.log) are
615/616 and 61/62. There is an exact null line at each:
the integer lifts (scales 4,1) have zero pure coefficient
and are checked on the raises and **all** occupied slots
in grades 0,1,4 over the integers. Thus the mixed comparison
forces a literal D miss at G1. This works per head copy.

Consequently D at G4 modulo pure has rank at least a-r by
the same G1-G2 orthogonality. The old pure copy exists by
[FREE-62185](FREE-62185.md). We have W4(G4)>=9+2(a-r).
Converting actual to raw subtracts 4,3,4 at G1,G2,G4,
respectively. Eliminating r gives

    raw12(G1)+2 raw12(G2) >= 4 raw13(S)-2,
    raw12(G4)+2 raw12(G2) >= 4 raw13(S)+3.

At [63467](ten_wall63467.log) and [63710](ten_wall63710.log)
a=1 and actual G2=7 force r=0. The former has five G1
against six needed, the latter ten G4 against eleven needed.

## A different cut with exact W3

Now require exactly W3=4S+6Z+6W+2V3 as in FIFTH-WALL,
and raw12(G4)>=6, hence at least ten actual G4. Then

    raw11(W)>=12  or  raw11(V4)>=10,    V4=3333.

For if not, actual W and V4 are at most 23 and 11 respectively
(add 12 and 2). See [63594](ten_wall63594.log) and the
[actual versus exterior calculation](ten_profile63594.rs).
No restriction on raw12(G3) is required.

If the forward pure X^4 sees G4 it is full on A4, as is D^4.
At W5 the V4 multiplicities at depths 1,2,3,4 are 2,3,3,2.
The dual pure D^5 sees V4 by [SPARE-TRACE](SPARE-TRACE.md):
at the extreme its blades have four negative labels and
one positive. Contraction with the four negative slots
spans the irreducible positive eight, which cannot all wedge
to zero with the nonzero complementary three-form. This gives
an eleventh, annihilating X W4. Thus X^5 must miss V4.

On the longitudinal ray the correction terms land in W3,W1,
neither containing V4. So the Clifford V4 span kills the top
at nonzero parameter by [LONGITUDINAL44](LONGITUDINAL44.md).
The five spin masks 15,7,11,13,14 give a highest V4 blade:
they maximize the coordinate sum and are exactly the weights
achieving that sum together. No opposite pair occurs. The
Clifford product is nonzero (equivalently use the exterior
symbol). This odd blade interchanges the two chiralities
128 and 44+84. It cannot connect 44 to 128 since the maximum
undoubled coordinate sum in their product is 2+3<6. By
adjunction it connects 84 and 128 in both directions. The
joint kernel of the invariant span is therefore just the
44 sector, also with multiplicity since the action tensors
with identity. But the Clifford G4 span kills that sector:
neither 44 times 44 nor 44 times 84 has a four-form by
antisymmetry and contraction (also after Hodge duality).
Thus the G4 part of the four-letter ray product vanishes
identically. Its constant term is X^4 on G4, a contradiction
even though a correction at height 14 could have type G4.

Otherwise X^4 misses G4. Now X W3 uses at most eight G4:
W3 is exhausted by depth sections, leaving just the borders
and middle. At least two G4 copies in W4* are killed by X^t.
At W5 there are 22 forward W by FIFTH-WALL, including the
E-detected extra copy. Hence Ann(X W4) contains at most one W.
Some nonzero G4 copy f in ker X^t therefore misses W under D.
As in FIFTH-WALL apply E* on the whole W input of S times G4.
E* f lands in D^2 top, necessarily by contraction to G3.
That contraction followed by D is nonzero: at axis 8 mask
34944 the last column of [the reader](ten_star4.rs)
is [96](ten_star4.log). Thus f is primitive. The
[length-nine slot test](ten_spare92p.rs) with G3 set to zero
has [nullity zero](ten_spare92p.log) at both heads
(drop4 false). This contradiction proves the alternative.
