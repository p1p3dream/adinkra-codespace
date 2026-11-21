# Exact algebraic connection elimination in the Einstein/RS continuation

Introduce an independent metric-compatible Lorentz connection
omega=omega_LC+K, with 605 components K_mu,ab, a<b. Keep the already bound
Einstein and RS coefficients -1/2 and +1/2. This specifies a first-order
continuation agreeing with the previous action through quadratic fermions.
Its induced quartic term is not presumed to be the entire 11D completion.

At an orthonormal point, modulo a divergence, its K dependence is

 S_K = (1/2) K^T H K + K^T J(psi),
 R_K = sum_(mu,nu,c) eta_mu eta_nu eta_c
       [K_mu,mu,c K_nu,c,nu - K_nu,mu,c K_mu,c,nu],
 (1/2) K^T H K = -R_K/2.

For independent a<b, the RS contribution is
K_nu,ab psi_mu^T C Gamma^{mu nu rho} Gamma^{ab} psi_rho/4.
Thus on sorted Grassmann pairs i<j, 4J is the matrix coefficient minus
its ordinary transpose in i,j. Construct every coefficient directly.

Compute the complete 605-dimensional Hessian on the GPU. Its index support
splits into 165 three-dimensional distinct-index blocks and eleven
10-dimensional repeated-index blocks. A proposed rational inverse with
common denominator18 must pass the full integer identity H W=18 I;
a failed proposal is not a certified inverse.

Construct all 605*binomial(352,2)=37,374,480 spin-current coefficients by
independent scatter and gather. Use exact integer tensor-core products to
form C=-W(4J), and independently replay them with DP4A. Check every
connection equation H C+18(4J)=0. Then

 K(psi)=C(psi)/72,
 S_torsion,4 = (4J)^T C / 576

is the uniquely eliminated torsion contribution, with all four-Grassmann
products understood in the exterior algebra. A compact factored polynomial
is sufficient for this elimination certificate; full quartic monomial
expansion and its supersymmetry variation remain separate.

Do not identify these 605 algebraic connection components with a finite
off-shell supersymmetry auxiliary-field completion. Do not assume the
first-order continuation needs no additional quartic terms or quadratic-
fermion corrections to delta psi. Those must be tested by the Noether
identity, not inferred from invertibility of H.
