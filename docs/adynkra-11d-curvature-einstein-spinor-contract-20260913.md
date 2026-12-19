# Covariant curvature-to-Einstein spinor identity

The next derivative-sector building block is the curvature term generated
by two covariant derivatives on a supersymmetry parameter. Use arbitrary
algebraic Riemann curvature, not a null-momentum physical metric basis.

With the bound orthonormal Clifford matrices, eta=(-,+,...,+), define
Ric_bd=sum_a eta_a R_ab,ad and R=sum_b eta_b Ric_bb. Verify

 Gamma^{mu nu rho} R_{nu rho ab} Gamma^{ab}
   = 4 eta_mu sum_a (Ric_mu,a - eta_mu delta_mu,a R/2) Gamma^a.

Antisymmetrization has unit weight. The product is not replaced by a
Weyl-only or Ricci-flat test. The coefficient four is fixed before running.
Together with [nabla_nu,nabla_rho]epsilon=R_nu,rho,ab Gamma^{ab}epsilon/4,
this is the Einstein-tensor term in the covariant RS gauge variation.
The sign convention for the curvature tensor must be retained when joining
an action variation.

Construct all 1210 independent algebraic curvature tensors: 55 diagonal
symmetric two-form pairs, 495 intersecting off-diagonal pairs and two
Bianchi-compatible tensors for each of the 330 sets of four distinct axes.
Check every tensor symmetry and first Bianchi coordinate, and verify an
identity matrix on the 1210 selected free coordinates. This proves basis
completeness, not just a dimension count.

Then verify all 1210*11*32*32 = 13,629,440 matrix coefficients of the
identity. Include controls showing that the scalar-curvature term is
necessary. All coefficient construction and arithmetic run on the GPU.

A pass is a covariant algebraic curvature identity. It is not the complete
Noether identity with flux derivatives, nonlinear fermionic terms or
quartic completion, and does not prove an off-shell multiplet exists.
For context, the curvature cancellation mechanism is reviewed in Freedman,
Some Beautiful Equations of Mathematical Physics, equations (52)-(57):
https://arxiv.org/pdf/hep-th/9408175 . The bound 11D coefficient test, not
that review's conventions or dimensional example, fixes this identity.
