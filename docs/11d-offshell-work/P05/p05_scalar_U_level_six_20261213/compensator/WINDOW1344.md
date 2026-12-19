# At least 88,080,384 generic components under the ordinary gauge hypotheses

The [ordinary metric hypotheses](../minimal_tower/edge641/PARENT.md)
imply multiplicity **at least 1344** in units of the 65536-dimensional
massive Clifford simple. Both parities count, after gauge but before
equations. In particular a strict local completion in this class needs
at least 14,680,064 more generic components than the pinned 117 carrier.
This is a size obstruction, not an existence or irreducibility theorem.

## Disjoint extension: 1121 through 1343

Keep the cuts in [BEYOND117](BEYOND117.md), with these justifications
for the increased budget. The same 15 packages exhaust it. Neither a
770 nor a 945 can occur: at height 4 their transverse tails are 44-9
and 36-9+1 respectively. A 320 is necessary to pay for the negative
nine, as is a 288 for the mixed derivative; even 770+320+288 is too
expensive. Higher even tops have no neighbour as before.

The 1120 package needs a separate argument now. Its height-3 face is
the two gamma-traceless eights-times-spinor tails, a pair of 56s or
Z-S with Z the 128: (9-1) times S restricts to the two 56s plus S.
If n=3 this requires at least one paired 288 to pay for the negative S,
which exceeds the budget. If n=4, only 54s can accompany it at the top;
with d such copies W1 contains d-1 copies of S and one Z. Even one
side needs d copies of S by top injectivity, impossible. Thus no such
package enters the projected-36 argument. In particular W1=(d+c)S
for the retained singlet tops, with c the number of paired 288s.

[Search](higher.rs) and [independent verifier](higher_verify.rs) match
[each of the 1106 inventories](higher.log). The latter uses the opposite
spin chirality, complete branching subtraction, and the exact 223-cost
interval; [counts](higher_verify.log) are:

* Singlet top: 540 fail grade 3 capacity, 422 more the joint grade 3,4
  test, 70 the [projected three-grade test](DESCENT.md).
* Spinor top: one fails the three-grade sum, 19 the single-spinor
  vector test from BEYOND117. All 54 others have c=2, with one each
  of the 120, exterior 210 and paired 252. Of these, 51 fail the
  grade-1 bound below; three pass that bound but fail at height 9.
* No other top occurs. As in the previous window at least four
  orbits are necessary. None of the positive inventory tests is a
  construction.

## The two-spinor case: the mixed bracket fixes the lines

Write A_j,C_j for the kernels on the two-dimensional top multiplicity
and its dual at grade j, for lowering and transposed raising respectively.
At height 10 the capacities g2,g3,g4 are 3,2,3. The [direct kernel
sums](THREE-KERNELS.md) must saturate on each side. Each grade 3
kernel has dimension at most one by [the mixed inequality](WINDOW1058.md),
so both are lines. One grade 4 kernel is a line and the other zero.
Interchange the two sides if necessary so A4 is a line. Then A2=C4=0
and C2 is a line.

Use a basis a,b along A3,A4. The differentiated mixed bracket gives

    A_i perpendicular to C_j whenever |i-j|=1.

Indeed pair the identity in [TRANSVERSE-JET](TRANSVERSE-JET.md)
on the left and right kernels. Both terms on the left vanish.
Left multiplication by a gamma absent from a blade adds the index;
one present deletes it. The indicated grade block is nonzero and
acts identically on multiplicity. Thus C3 annihilates b and C2
annihilates a, so C3,C2 are respectively the dual lines a*,b*.

**Grade 1 is forced by transfer, not by a list of masks alone.**
A0 contains A3 but meets A4 trivially, hence A0=A3. C0 contains
C2 and C3 and is full. In particular gamma_i times gamma_i is I,
so A1 annihilates all of C0 and is zero. Conversely gamma_i times I
is gamma_i, so C1 annihilates A0 and lies in C2. A line in both C1
and C2 would lose 0,1,2 and have at most two grades. Thus C1=0.
Both first images need two vector slots each, whence

    g1 = 2 + number of 45s - 1 + 1 - 1 ≥ 4.

The present grades on a,b,a*,b* are precisely 124,0123,124,134.
The first images split along these lines as Spin spaces: each kernel
is coordinate, and each grade active on both lines has rank two.
This says nothing about splitting as charge modules.

## Seven copies needed, only six available

Count the gamma-traceless two-form spinor T2 of dimension 432 at
height 9. The mixed swap pairs a with a* and b with b*. On T2
only grades 2,3,4 enter. The respective submatrices of the
[swap Gram](../minimal_tower/edge641/flip.log) use 24 by 24 and
23 by 34. Their determinants are -31457280 and -52428800; the
[second normalization](../minimal_tower/edge641/flip_check.log)
multiplies both by four. Nonzero diagonal changes of coordinates
do not alter these ranks. This uses four copies.

Now restrict the lowering two-word image by applying F after X,
retaining the charge label as an index, on the two grade-2 copies.
The [conjugation equation](../minimal_tower/edge641/BRIDGE.md)
on 124 has unique coefficients (11,6,2,-1)/14. On 0123 the
intersection classes (0,0),(1,0),(2,1),(3,1) give (4,0,1,1)/4
uniquely. [Signed count](kernel432.log) and [literal Clifford
polarization](kernel432_check.log) agree. For an output on the other
line the right hand side is zero: the identity has no such projection
and F(v)X(v) on the top returns the original line, not its partner.
The same full-column ranks therefore make the alternating terms zero
there. Terms factoring through the top spinor are zero on T2 regardless.

On T2 the intersection-one operator has eigenvalue -2 by the
[earlier polynomial and traces](../minimal_tower/edge641/norm_check.log).
The two diagonal coefficients are therefore 1-2(6/14)=1/7 and
1-2(1/4)=1/2. The composite has rank two on multiplicity, so the
lowering two-word image needs two copies, even if one allows mixing.
The opposite 124 diagonal alone forces at least one. These add to
the mixed rank by [the three contributions](../minimal_tower/edge641/PARENT.md).

Available: the simple's second descent gives (36+84) times 2S, or
four T2 copies. The first descent gives S times the height-2 face,
adding two: the 120 contributes one, and the 210 and paired 252
together give G4, contributing one. The 45 and 10 add none. The
height-1 face contributes no T2: only spinors and 128s occur there.
Thus 4+2+1 > 4+2, excluding the last three records.

Checks: [count and mutations](kernel432.rs), [second frame, swap
minors and line masks](kernel432_check.rs). This computation does not
identify the 583 ordinary vertex content with the 256 nonzero-null
wave or the 329273 matched-image defect. No assumption of a kinetic
pairing or a finite unconstrained superfield resolution was used.
