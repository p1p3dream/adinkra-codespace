# Local supersymmetry Noether identity through one gravitino

## Precise result

For the declared covariant action and transformation below, every term
linear in the gravitino in the local supersymmetry variation cancels,
modulo a spacetime divergence and the identity dF=0. The metric and three-
form are arbitrary, not solutions of their equations. The supersymmetry
parameter is an arbitrary spacetime-dependent spinor.

This is nonlinear in the bosonic fields but only the one-gravitino part
of the variation. It is not the complete higher-fermion Noether identity,
off-shell supersymmetry algebra closure, an auxiliary-field completion,
a pure-spinor interaction comparison or a Gates scalar-U reduction.

## Declared action and transformation

Use the torsion-free metric spin connection and the bound physical gamma
and charge-conjugation convention. The action through quadratic fermions is

 S_b = -1/2 integral R vol + 1/4 integral F wedge star F
       + 1/12 integral A wedge F wedge F,
 S_psi2 = 1/2 integral vol psi^T C Gamma^{mu nu rho} nabla_nu psi_rho
          + 1/8 integral vol psi^T Mhat(F) psi.

Mhat is precisely the covariant rank-six/rank-two Pauli matrix whose full
coordinate construction and antisymmetry were checked. Work in an
orthonormal frame at a point, then use covariance. The bosonic variations
are the actual bound BF_h and BF_A maps applied to epsilon and psi. The
leading fermion variation is

 Delta epsilon = 2 nabla epsilon + J(F) epsilon,
 J(F)=J6(F)/6,
 J_mu(F)=[Gamma_mu^{abcd}-8 delta_mu^a Gamma^{bcd}]F_abcd/144.

The first gamma is fully antisymmetric of rank five, with lowered mu.
The metric and flux coefficients come from the complete covariant
transformation join, not an imported phase convention. Terms quadratic in
psi in Delta and quartic terms in the action cannot contribute to the
one-psi variation, so they are not needed for this bounded statement.

## Fermion Euler operator and parameter derivatives

The formal fermion Euler operator on a bosonic background is

 E_psi = C Gamma^{mu nu rho} nabla_nu + Mhat^{mu rho}(F)/4.

The Pauli factor is doubled by variation of the antisymmetric Grassmann
bilinear. E_psi is formally antisymmetric: the combined vector-spinor
kinetic matrix is symmetric before integration by parts, and Mhat is
antisymmetric. The metric-compatible torsion-free derivative preserves
the measure, charge pairing and gamma matrices.

Apply E_psi to Delta epsilon. The F nabla epsilon coefficient vanishes
by the complete parameter-jet identity

 C Gamma^{mu nu rho} J6_rho = -3 Mhat^{mu nu}.

Thus (-3/6) Mhat nabla epsilon from the kinetic term cancels
(2/4) Mhat nabla epsilon from the Pauli term. The remaining contributions
are curvature, first derivatives of F, and F squared. There are no other
terms: the gamma matrices are covariantly constant and the antisymmetric
mu,nu,rho kinetic tensor reduces the two parameter derivatives to curvature.

## Curvature equals the metric Euler contribution

Use [nabla_nu,nabla_rho]epsilon=R_nu,rho,ab Gamma^{ab}epsilon/4.
The factor two in Delta cancels the factor one-half from antisymmetrizing
the two derivatives. The complete curvature identity gives

 (1/4) C Gamma^{mu nu rho} R_nu,rho,ab Gamma^{ab}
   = C G^mu_a Gamma^a.

The metric Euler variation of -R/2 with respect to the covariant metric
is +G^{mu nu}/2. The two symmetric terms of BF_h give exactly the same
C G^mu_a Gamma^a coefficient. This fixes the action-level sign and factor.
The comparison uses the curvature convention stated in the bound contract.

## First flux derivatives equal the three-form Euler contribution

The same -3 coefficient gives the flux derivative term -Mhat(nabla F)/2.
The complete first-jet decomposition is

 Mhat(nabla F) = B6(dF) + BF_A^T div(F).

For F=dA the first term vanishes as an identity. The kinetic three-form
Euler term of +F wedge star F/4 is -div(F)/2 in sorted coordinates. Thus
this part of E_psi Delta equals BF_A^T E_A without imposing E_A=0.

## F-squared equals the stress and Chern-Simons Euler contributions

All factors can be fixed from the already certified polarized identity
6H-P-12C=0, now verified for arbitrary four-forms and full vector-spinors.
At coincident arguments F,F, P=2 J6(F)^T Mhat(F). Therefore

 [Mhat(F) J6(F)/24]^T = -P(F,F)/48,

using the independently checked antisymmetry of Mhat. For a single F,
the bosonic variation from the stress and Chern-Simons terms is

 -H(F,F)/8 + C(F,F)/4 = -P(F,F)/48.

The factors one-half relative to the two-distinct-leg polarized test are
essential. The Chern-Simons variation is three times its action coefficient,
while the stress variation follows from the density and four inverse
metric factors in F wedge star F. Hence these terms also give precisely
BF^T E_b in E_psi Delta.

## Noether-adjoint assembly

The three comparisons prove, on arbitrary bosonic backgrounds with F=dA,

 E_psi Delta = BF^T E_b,

as a zeroth-order operator on the local parameter. All parameter derivatives
have already cancelled. Taking the formal adjoint and using
E_psi^dagger=-E_psi yields

 Delta^dagger E_psi = -BF E_b.

This cancels the bosonic BF variation in delta S through first order in
psi, modulo the integration-by-parts boundary term. Neither bosonic nor
fermionic Euler equations were used to obtain this cancellation.

## Evidence and remaining frontier

The proof combines the complete curvature, covariant transformation,
parameter-jet, first-flux-jet and algebraic F-squared coefficient witnesses.
It is a written mathematical assembly bound to those artifacts, not a
machine-checked proof in a formal verification system. It recovers a bounded
part of established supergravity, not a new interaction.

The next missing Noether terms have three gravitini. They require the
quadratic-fermion correction to the supersymmetry transformation and the
quartic-fermion action, including the torsion convention. The previous
on-shell three-fermion cubic test does not supply those off-shell terms.
That is the next interaction target, not another physical cubic replay.
