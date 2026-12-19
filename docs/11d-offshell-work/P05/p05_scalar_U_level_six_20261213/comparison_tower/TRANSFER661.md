# Closing the two gaps by charge identities

Under the [strict free-deletion hypotheses](FREE-DELETION.md),

    rank_T C >= 661 · 65536 = 43,319,296.

This bound uses **no fifth-harmonic predecessor estimate**. The
[correction](NO-SPINOR640.md) stands. Use [LOOPS651](LOOPS651.md)
through 640 and for 642 to 650, and [RETURN661](RETURN661.md)
for 651,652 and 654 to 660. Here are the remaining two tests.
They are independent of the unsupported high-harmonic argument.

## A vector row fixes the spinor derivative at 641

The [remaining row](ten_627.log) has one S and one V, no scalar or
55. Normalize the vertex arrow S to V to beta(s,a); this is nonzero
by VECTOR615. Write A_s=Q_s(0) and L for the derivative of f in
a unit direction p. Differentiate [f,Q_s]=Q_{gamma(momentum)s}
from S input to V output. Both f0 blocks vanish by multiplicity
one. The term L A_s cannot contribute: to reach V by L requires
1,55 or traceless Sym² V. The first two are absent, the last is
absent from S tensor S. Therefore

    pr_V A_s L a = -beta(gamma(p)s,a).

Take the v component and identify J(s,-) with a spinor. The right
side becomes gamma(p) gamma(v) a by skew adjunction. The only sources
for the left side are S and 320. Taking the gamma trace discards 320,
**regardless of its multiplicity or of any outgoing vertex arrows
from V**. Writing L on the S diagonal as lambda gamma(p), one has

    11 lambda gamma(p) = sum_i gamma^i gamma(p) gamma_i
                       = (2-11) gamma(p).

This is checked on [all 352 basis inputs](ten_transfer.log) with
a sign mutation at each. But the [forward](ten_pf640.log) traces
(1,12,25,24,24,27) have alternating weighted sum 3, not ±9,
and [opposite](ten_pf640_alt.log) traces give -3. Apply the
Pfaffian inversion of PFAFFIAN606. This also gives an alternative
test at 595 where the generic absolute numerator was 65.

## A rank-one return obstruction at 653

In fact the following test does not use the multiplicity of the vector
or the spinor. Assume one scalar, two copies each of 165 and 330,
no 462, and at most two copies each of the possible heads. These
conditions hold at [653](ten_651.log).

Let a generate the scalar. Then f0 a=0. If all triple words kill a,
its depth is at least seven by freeness on nine charges. The only
possible primitive depths are then 11 and 13; ONE-SCALAR would need
a third copy of one head. Thus some triple survives. It is primitive
since f0 a=0, and the [triple means](ten_606.log) require that
**both** types T=165,330 occur in the two-letter image of a.

Write P for the spinor multiplicity space and b:P -> k for the
nonzero arrow to the scalar. For each T let U_T be its arrow to
P. Then b U_T is nonzero by PAIR-GATE applied to the scalar
functional. But U_T kills the T direction obtained by two letters
on a: its further projection to S would be a triple projection
to S, absent from the primitive third exterior power. Here T
occurs once in the exterior square, so the full S tensor T
domain of this last projection is tested. Hence U_T has rank
exactly one and b is injective on its image.

Use the [three loop rows](LOOPS651.md) with **both** extra columns.
In the same gamma-word normalization let R_j denote the product on
P through the j-form. Put L=R_0=c b, where c is the nonzero
scalar-to-spinor arrow, and H=R_2 through the 55. The matrix is

    R_1  R_3  R_4   L   H
     -2  -10   20   2  10
      1   -9    6   1  -1
     -1    3   18   1  -3

with first determinant 480. [Bit calculation](ten_loop653.log)
and [wedge calculation](ten_transfer.log) yield

    R_3 =  L/15 + 2H/3,        R_4 = -L/15 + H/3.

All loop products raise the vertex filtration by two, hence are
nilpotent, and bc=0 since f0 a=0. If bH=0, both bR_3 and bR_4
vanish. By injectivity on the two images this forces both products
zero and hence L=0. If bH is nonzero, each product has rank one
and row space spanned by bH. Since L=5(R_3-2R_4), its row space
k b must coincide with k bH. This would give H a nonzero left
eigenvalue, also impossible.

Thus 653 is excluded even allowing arbitrary 55 multiplicity. The
argument does not apply unchanged with an extra 462 loop. Neither
this test nor the bound proves existence or irreducibility.
