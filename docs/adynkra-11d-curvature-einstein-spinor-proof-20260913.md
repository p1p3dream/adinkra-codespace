# Full 11D algebraic curvature identity

The contract passes for all 1210 algebraic Riemann basis tensors and every
11 x 32 x 32 vector-spinor matrix coefficient: 13,629,440 zero residuals.
All 17,715,610 curvature-coordinate symmetry/Bianchi checks pass. An
identity block on 1,464,100 selected free-coordinate comparisons certifies
linear independence of the complete constructed basis.

For completeness, a pair-symmetric bilinear form on Lambda^2(11) has
55*56/2=1540 coordinates. The independent four-distinct-index first
Bianchi equations remove 330 coordinates. The construction supplies the
remaining 1210 coordinates explicitly, with an identity on the selected
free entries. Thus no algebraic curvature channel is omitted.

The maximum left and right matrix coefficients are both 4. Dropping the
scalar-curvature contribution changes 19,360 coordinates. There are no
Ricci-flat, Einstein-background or physical-polarization assumptions.

Memcheck, synccheck, ordinary execution and replay agree on payload
5eb613fd5c2e5d046544190154af969dd005d2d5cc096d1fc07d7bee02f8b864.
Normal execution takes 0.256 seconds and replay 0.250 seconds. The payload
exports the sparse curvature basis, Ricci/scalar contractions and both
complete sides of the spinor identity.

The verified identity is Gamma^{mu nu rho} R_nu,rho,ab Gamma^{ab}
=4 G^mu_a Gamma^a. With the stated spinor-curvature commutator, it identifies
the Einstein-tensor contribution to the covariant RS gauge variation.
The standard cancellation mechanism is reviewed, in a four-dimensional
example with its own conventions, in Freedman, equations (52)-(57):
https://arxiv.org/pdf/hep-th/9408175 . That example is context, not an
unverified premise replacing the complete 11D coefficient test.

A full action-level normalization join and the flux derivative, torsion
and higher-fermion sectors remain separate. This is not a complete local
supersymmetry Noether identity, an auxiliary-field completion or an
irreducibility theorem.
