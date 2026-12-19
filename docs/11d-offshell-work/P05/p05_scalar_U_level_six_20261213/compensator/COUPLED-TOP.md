# The first coupled boundary: where the 256 reappear

These are **two-height necessary conditions**, not a 32-charge field
construction. At the [1728 boundary](THREE-ORBIT.md), the top is V+Z,
the transverse 16 and gamma-traceless vector spinor Z=128. The next
height is V tensor (V+Z). Write G_r for r-forms on the transverse
nine-vector and D_r for the simultaneous kernel of wedge and
contraction in 9 tensor G_r. The minuscule spin rule, or subtraction
of V tensor V from 9 tensor V tensor V, gives

    V tensor Z = G1 + G2 + G3 + G4 + D1 + D2 + D3 + D4,
    dimensions = 9 + 36 + 84 + 126 + 44 + 231 + 594 + 924.

These are eight different types. Thus at height 10 there is one G0,
two each of G1 through G4, one each of D1 through D4.

## First-jet calculation

Test one top Z at a time, for X and for transposed Y. A present channel
is a nonzero projection of X(V)Z. In one copy the projected map is unique
up to scale. For z=(z_i) with sum gamma_i z_i=0 put

    y_(i,J) = vᵀ gamma_J z_i,     |J|=r.

For the D_r projection remove the wedge and contraction components,
whose orthogonal projectors are wedge* wedge/(r+1) and
contract* contract/(10-r). For G_r one can use wedge from r-1, or
contraction from r+1 when r<4: expand the gamma trace to relate these.
The map to G4 uses wedge from 3. These maps are nonzero; no change
of scale affects the mask tests. Bits 0..3 denote G1..G4 and 4..7
denote D1..D4 for Z. For V use bits 0..4 for G0..G4.

[Gram check](coupled.rs): project H(q)X(q) onto the input Z and
equate to the identity at the first basis label. The 128-vector basis
uses a single free z_i and solves for z_9. Each channel contributes its
Gram with an unknown scalar multiplier. All 16384 ordered entries yield
[50 minimal supports](coupled.log); this test alone is not sufficient.

[Skew check](coupled_skew.rs): for each present output projection P
apply the [first-jet row argument](THREE-KERNELS.md) to X(v)z. The
unknown alternating row on the present input channels must produce

    (uᵀv) P(v,z) - (vᵀv) P(u,z),

up to an overall sign. It suffices to disprove the equation even
allowing independent rows at different outputs. Use the full ambient
tensor indices for hooks: extend a map by precomposing with their
equivariant projection. Represent each form index J by gamma_J, and
each hook coordinate (i,J) by gamma_i gamma_J, with the vector index
kept distinct from the exterior list. Under axis sign changes these
transform by their index parities. The only possible matrix for a row
and column pair is proportional to the product of the first matrix
and the transpose of the second, and must be skew. Signed permutations
identify coefficients at equal intersection counts, with the two
distinguished vector indices marked. The product carries the actual
ordering signs.

The [first computation](coupled_skew.log) uses a binary Clifford
basis and predicts the only possible u index from the other three,
checking shifts. The [control](coupled_control.rs) uses octonion signs,
solves the gamma trace at the other end, uses wedge for all low
channels, takes high rather than low exterior indices, groups by all
16 membership counts, visits all nonzero output indices without the
XOR rule and eliminates from the opposite end. Both use exact
checked integer operations. [Both](coupled_control.log) give the
same **68 of 255** nonempty supports. All 68 also pass the Gram test.
This does not certify the omitted cross equations.

## A forced alternative

Combine the eight V masks with the 68 Z masks on both sides.
The G0 slot and each hook slot can be used by at most one side since
X and transposed Y images annihilate each other. For each G1..G4,
count the four possible users (two top types on each of two sides).
If more than two use the type, some two on the **same** side must
share a multiplicity line. This follows by adding the two ranks,
not by assuming that the top types transform independently.

[Enumeration](coupled_join.rs) and [counts](coupled_join.log):
there are **26 ordered choices** with no forced sharing. Every one
requires mask 20 on a Z side. Consequently at this boundary either

* there is an actual common first-image copy for the two inequivalent
  top types on at least one side, or
* one Z side has **exactly** G3+D1, i.e. 84+44.

The count does not forbid sharing in the second alternative. It does
not test whether the 26 solve the coupled equations. The second case
has an additional consequence. X(q) is then an isomorphism Z to that
128-dimensional image for every unit q. Its square vanishes at the
vertex, so X(q) kills the entire image. This holds for all unit q and
hence all labels by linearity. Y also kills the image by anticommutation.
On the dual side exchange the roles and transpose. Thus an entire
44+84 subspace in this height is killed by every vertex charge on
the applicable side.

## Direct control of the small block

For a symmetric Euclidean Clifford frame define

    A_ij = vᵀ(gamma_i z_j + gamma_j z_i),
    B_ijk = vᵀ(gamma_ij z_k + gamma_jk z_i + gamma_ki z_j), i<j<k.

A is traceless. With the full ordered norm on A and the increasing-index
norm on B, [literal check](coupled_square.rs) gives

    ||A||² + 2 ||B||² = 4 ||v||² ||z||².

This is a polynomial identity with bilinear forms, not Hermitian
conjugation after complexification. [All 2,228,224 polarized entries](coupled_square.log)
pass; changing the relative sign, halving the coefficient or deleting A
fails on 94976, 94976 or 92544 entries respectively. Thus the small
square itself is consistent, with inverse at unit q supplied by its
weighted transpose divided by four. The reverse identity follows from
equal dimensions. This gives the familiar 128 versus 44+84 pattern
on these two heights, **not** a new physical wave count or an embedding
of the nonzero-null multiplet. The unresolved issue is the common
action on the remaining heights and multiplicity lines, not another
test of this square.
