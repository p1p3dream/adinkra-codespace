# The last three-orbit support fails by two transverse channels

Use [the mixed-bracket identity](TRANSVERSE-JET.md) and the
[14-support reduction](THREE-ORBIT.md). Work in exactly the local
ordinary metric component setup there. **No massive multiplicity with
three outer orbits works, at any multiplicities.** Together with the
previous one- and two-orbit exclusions this requires at least four.
No assumption of finite charge projective dimension, a scalar parent,
an action or compatibility with one particular pure-spinor map is needed.

## The remaining line

The mixed dimension test requires a top neighbour. Of lines 3,7,11
that have one, the first two already fail the earlier grade tests.
Line 11 has doubled D5 labels 44000,51111,53111 with positive
multiplicities a,b,c, pairing last signs. At top height 13 the transverse
Spin(9) module T restricts to b pairs of 8s and c pairs of 56s:
take the D4 tail on the top face. Equivalently

    T = (b-c) S + c Z,

where S is the 16 and Z the gamma-traceless vector-spinor 128.
Indeed S restricts to the two half-spin 8s, and Z = 9⊗S - S restricts
to 8(vector) times their sum, hence each 8 and each 56. Restriction on
characters is injective since the torus is common. Negativity would
already exclude a candidate. By parity only 44000 can add at the next
height. Its D4 tail 4000 is the traceless symmetric 35 on eight axes.
As a virtual Spin(9) character this is 44 - 9, since the traceless
symmetric square on nine axes restricts to 35 + 8 + 1. Therefore

    U = S ⊗ T + a(44 - 9).

## Capacity versus transfer

Use A=ker X, B=im Y inside P=S⊗T after identifying S* with S.
These are Spin(9) submodules. Write A_j,B_j,P_j,U_j for multiplicities
of G_j = Λ^j(9). From YX=0, type by type,

    P_j - A_j + B_j ≤ U_j.

Consequently B₁ ≤ A₁ - a, and B₂ ≤ A₂. But (gamma_i ⊗ 1)A ⊂ B
for every i. Both adjacent transfers G₁ -> G₂ and G₂ -> G₁ induce
invertible maps on the ambient multiplicities, so

    B₂ ≥ A₁,       B₁ ≥ A₂.

This gives A₁ ≤ B₂ ≤ A₂ ≤ B₁ ≤ A₁ - a, impossible since a>0.
No assumption that the subspaces split along the S and Z copies
is made.

## Why each transfer has full multiplicity rank

Each of S⊗S and S⊗Z contains G₁ and G₂ once. For the former use
Clifford grades 0 through 4; for the latter tensor those grades with
the nine-vector and subtract the original grades. At grades 1 and 2
the adjacent exterior powers each contribute one copy before subtraction.
There is one vector-labelled intertwiner between grades 1 and 2
in either direction (wedge and contraction). Thus after projection
each transfer is the fixed intertwiner tensored with a multiplicity
matrix, diagonal by top summands. It suffices to show that neither
diagonal scalar is zero. The reverse transfer is the transpose with
respect to invariant compact forms since gamma_i is symmetric.

On S⊗S use matrices with gamma acting by left multiplication: gamma₂
takes gamma₁ to gamma₂ gamma₁, a nonzero two-form. On S⊗Z represent
a vector by y_j = δ_(j1) I and a two-form by
z_j = δ_(j1) gamma₂ - δ_(j2) gamma₁, followed in each case by the
orthogonal projection onto the right gamma-traceless part

    (Pz)_j = z_j - (sum_l z_l gamma_l) gamma_j / 9.

Left multiplication commutes with P. The Hilbert-Schmidt contraction
of Pz with gamma₂ Py equals the contraction of Pz with gamma₂ y,
namely 16(1-2/9) = 112/9. This also proves that the displayed projected
embeddings are nonzero. The proof concerns the **rank** of the transfer,
not a preferred choice of scale for the projected copies.

This rules out three types, not all strict off-shell theories. The
nonzero-null 256, ordinary origin 583 and matched defect 329273 are
distinct; none is a substitute for either first-height capacity.

[Exact checks](adjacent.rs) in two real Clifford frames give [2916
entries per transfer per direction](adjacent.log), with 36 positive,
36 negative, 2844 zero and the required 1008/81 normalization on Z.
Omitting the projector or reversing one transfer sign fails. The same
check reads the 14 earlier supports and checks the dual inequality sum.
