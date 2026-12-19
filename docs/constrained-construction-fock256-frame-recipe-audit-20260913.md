# Independent audit of the SQPGATE1 versus anchor frame repair

This note audits the proposed repair analytically. No GPU run was launched
by this review. The failed preflight remains failed and must be preserved.
The sealed physical gamma and scalar14 inputs are unchanged.

## The missing recipe bridge

Write G for the SQPGATE1 gamma matrices and A for anchor::gam. The recovered
relation to be checked on all11264 entries is

    G_z=A_z,       G_vi=-A_vi,       G_wi=-A_wi.

Let H=G_z. Since H²=I and H anticommutes with all ten null-basis generators,

    H G_A H = A_A

for every vector index A. The old physical fixture R joins the ANCHOR
recipe, not directly G. Thus R H, rather than R alone, is the corresponding
base join for the SQPGATE1 recipe. Matching the names of the vector indices
was insufficient. This explains why a scalar charge normalization repair
alone could pass C while still failing slash and momentum metric.

## Correct composite spinor matrices

Set U=G_v1-G_w1. The null pairing is1/2, so U²=-I. The proposed matrices are

    R2'=-R2 U,       S'=U Sraw,

with old Sraw R2=R2 Sraw=2I. Directly,

    S' R2'=-U Sraw R2 U=-2U²=2I,
    R2' S'=-R2 U² Sraw=2I.

No extra imaginary scalar is necessary. All actual entries and both inverse
products should be checked after the recipe bridge, before creation words.
The older attempted i Gamma_z U expression belongs to an unjoined recipe
and is not equivalent to this corrected composite.

## Slash, charge and momentum-metric signs

The old anchor vector map has
A_w1 -> (i/2)(Gamma_phys0+Gamma_phys1). Since A_w1=-G_w1, the old fixture
satisfies

    slash(p_phys) R2 = +2i R2 G_w1.

The Clifford relation gives G_w1 U=-U G_v1. Therefore

    slash(p_phys) R2'
       =-2i R2 G_w1 U
       =+2i R2 U G_v1
       =R2'(-2i G_v1).

The saved old charge congruence is R2^T C_phys R2=-2i C_can. Symmetry of
C_can G_A with antisymmetric C_can implies G_A^T C_can=-C_can G_A.
Consequently

    U^T C_can U=-C_can U²=C_can,
    R2'^T C_phys R2'=-2i C_can.

Multiplying by the verified slash identity yields

    R2'^T C_phys slash(p_phys) R2'
       =(-2i C_can)(-2i G_v1)
       =-4 C_can G_v1.

Thus the proposed slash, C and B target signs are mutually consistent.
The active upper16 and radical lower16 split is preserved with the desired
physical null ray. It must still pass the explicit lower-charge zero and
all16 active-Clifford joins in the final executable gate.

## Transverse orientation and scalar14

Conjugation by U sends G_v1 to -G_w1, G_w1 to -G_v1, and every vector
orthogonal to v1-w1 to its negative. On translating G back to the anchor
recipe, the COMPOSITE vector map relative to the old physical anchor is

    v1 <-> w1,       z -> -z,
    vi -> vi, wi -> wi for i=2,...,5.

This is the same ray swap plus transverse z reflection intended originally.
The corrected spinor matrix looks different because it now includes the
previously missing gamma-recipe bridge. The epsilon9 orientation issue
therefore does not disappear. The final36 Lie joins and all three tensor
factor maps must use this actual transported frame.

The Clifford degree of U in the32-spinor recipe is not by itself the
boson/fermion parity of the256-dimensional physical/Fock intertwiner.
Retain the measured vacuum parity and the separate scalar14 variance,
ordinary invariant Gram and Koszul conventions. No scalar14 tensor or
sealed physical normalization is changed merely to make this new join pass.

## Acceptance

The fix is clean with the full gamma-recipe relation as premise. Require
its complete11264-entry check, both spinor inverse products, full slash/C/B
checks, all16 active joins and radical-zero checks, all36 Lie joins, and
four matching validation modes before sealing. Failed earlier preflights
must remain visible, not be relabeled successful.
