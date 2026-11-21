# Published quartic connection convention join

Source: Bossard, Kleinschmidt and Sezgin, arXiv:1907.02080v3, Appendix C,
equations C.1-C.3. https://arxiv.org/pdf/1907.02080v3

Use the algebraic bilinear convention map from source barred bilinears to
minus our charge-conjugation bilinears, with source parameter twice ours,
source metric and three-form unchanged, and action normalization -1/2.
This specifies a coefficient-convention comparison, not a new dynamics
claim or an assertion about a Dirac-adjoint real-structure identification.

At a flat frame compare every canonical Grassmann-pair coefficient of the
source's hatted connection, stationary connection and hatted four-form to
the previously constructed G4, C72 and G2. In our bilinear convention:

 B_mu,ab = psi_mu C Gamma_a psi_b - psi_mu C Gamma_b psi_a
           + psi_a C Gamma_mu psi_b,
 P_mu,ab = psi_n C Gamma_(mu ab)^(np) psi_p,
 H_abcd = psi_[a C Gamma_bc psi_d], with normalized antisymmetrization.

The three exact coefficient equalities to test are

 G4 = B,   C72 = 18 B + 9 P,   G2 = 6 H.

The flux comparison multiplies by 4 and computes the complete 24-term
antisymmetrization, avoiding fractional coefficient arithmetic. The gamma5
in P is fully antisymmetric, not a product of a gamma3 and gamma2. The
first three indices are lowered and the final two are raised.

All 605*61776 connection coefficients and 330*61776 flux coefficients
must agree. This is an independent explicit formula join rather than a
second execution of the parameter-derivative construction. Four execution
modes, input hashing, GPU-only coefficient evaluation and nonzero controls
are required. A pass identifies these bilinears with the published ones;
it does not on its own prove all action coefficients, full local Noether
invariance, or irreducibility.
