# Unrestricted one-derivative three-gravitino Noether test

This is the required extension beyond the quartic gauge slice. At zero
bosonic fields in the interaction expansion, let one gravitino carry an
arbitrary first derivative and the other two be undifferentiated. Set the
derivative momentum to e0, use all352 differentiated vector-spinors, all
61776 antisymmetric constant pairs and all32 local parameters. There are
695,844,864 rows. The parameter carries momentum-e0.

All tensors are Lorentz covariant and the coefficient is homogeneous of
degree one in the derivative momentum. Complete component coverage at e0,
followed by covariance and homogeneity, covers the open timelike set, hence all momenta by polynomial identity. No Euler, gamma-trace,
transversality or physical-state restriction is imposed.

## Candidate transformation, including the vielbein gauge join

Use the parameter-derivative-derived omegahat and Fhat corrections in
2 nabla(omegahat)epsilon+J(Fhat)epsilon. In numerator12 notation this gives

 Lhat = 3 sum_(a<b) Gamma^{ab} G4_(mu,ab)
        + sum_F J6_mu(F) G2_F.

The component action was expanded in symmetric vielbein gauge. The
covariant vielbein variation has an antisymmetric part, so also include
the compensating Lorentz transformation. Its parameter is
lambda_ab=(epsilon C Gamma_b psi_a-epsilon C Gamma_a psi_b)/2,
and its spinor action contributes

 delta psi_comp = (1/4) sum_(a<b)
  [epsilon C Gamma_b psi_a-epsilon C Gamma_a psi_b] Gamma^{ab} psi.

This term must not be omitted merely because it vanishes on the earlier
pure-gauge differentiated mode. The sign follows from
(delta_L v)_mu,a=lambda_a,mu=-lambda_mu,a and delta_L psi=lambda_ab
Gamma^{ab}psi/4 with a,b summed over both orders.

These terms form a specified candidate, not an assumed full nonlinear law.
A failed unrestricted identity rejects this candidate/contact ansatz;
it is not an impossibility theorem for all higher-fermion completions.

## Source and contact coefficients

Retain the three quartic polynomials T,W,X and their oriented pairing
coefficients from the preceding contract. Their local variations remain
-QT/144,-QW/8,-QX/4. The first pairing (epsilon,differentiated fermion)
can now be nonzero and must be included.

For an unrestricted differentiated fermion, the metric vertex V16 contains
both the spin-connection term and minus the transpose of the first metric
variation of C Gamma^{mu 0 rho}. Explicitly that metric variation is

 D_h = 4 tr(h) C Gamma^{mu 0 rho}
 -4 eta_mu h_mu,a C Gamma^{a 0 rho}
 -4 eta_0 h_0,a C Gamma^{mu a rho}
 -4 eta_rho h_rho,a C Gamma^{mu 0 a}.

Its combined vector-spinor matrix is symmetric. Therefore
V16_h=2 sum_(nu,b>0) h_nu,b J4_(nu,0b)-D_h.
The three-form term is still -4 Mhat(F_0abc), or zero if A contains0.

Let B16 be the complete antisymmetrized BF/V16 contraction. Let Ccomp be
the antisymmetrized Lorentz-compensator contraction with the free RS
Euler operator at e0, without its factor1/4. Let LhatE be Lhat contracted
with that same Euler operator. The coefficient equation multiplied by144 is

 x QT+18 y QW+36 z QX = 9 B16+36 Ccomp+12 LhatE.

Compute every coefficient with guarded exact integer tensor products and
full independent DP4A comparisons. Solve for the entire affine quartic
coefficient family, preserving null directions; verify the resulting
particular and kernel on all rows over the integers. For an inconsistent
system, certify the column rank and an augmented nonzero minor.

This checks the zero-boson, one-derivative three-gravitino sector. A pass
still leaves flux times three-gravitino terms, higher-fermion terms,
full nonlinear algebra closure and the superfield reduction problem open.
