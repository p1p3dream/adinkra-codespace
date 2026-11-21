# All derivative-of-parameter flux coefficients cancel

The complete 40,888,320 coefficient test passes with c_h=-3 taken from
the actual covariant transformation join. No additional coefficient was
fitted. The exact identity is C Gamma^{mu nu rho} J6_rho=-3 Mhat_mu,nu.
There are 570,240 nonzero Pauli controls. Both sides have maximum magnitude3.

Because the leading derivative transformation is 2 nabla epsilon and the
Pauli Euler coefficient is 1/4, division by6 gives precisely cancellation
of the F nabla epsilon terms in the fermion Euler operator applied to the
bosonic-background supersymmetry transformation. All four-form, vector
and spinor components are covered without imposing field equations.

Memcheck, synccheck, ordinary execution and replay agree on payload
 e457271e7f29789a895683a66a9ec7a63c2b42dd40746818c9c148bafdc4af5e.
Normal execution takes 0.305 seconds and replay 0.295 seconds. The payload
exports the complete contracted matrix; its right side is fixed by the
bound Pauli factors and transformation coefficient.

This is one part of the local Noether assembly. Curvature, first flux
jets, flux-squared terms and functional-adjoint signs require their own
bound checks and written combination. Higher-fermion terms remain open.
