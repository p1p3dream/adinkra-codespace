# Full derivative-of-flux decomposition for the local supersymmetry identity

Use arbitrary first jets nabla_nu F_abcd: 11*330=3630 independent inputs.
No field equation or Bianchi condition is imposed during coefficient
verification. Decompose the bound Pauli matrix contraction into the two
covariant channels

 Mhat_{mu,nu}(nabla_nu F)
   = (C Gamma^{mu a1...a5})(dF)_{a1...a5}
     + sum_(a<b<c) BF_A^(abc)^T (nabla_nu F^{nu abc}).

The first sum uses sorted five-form components without extra factorials.
The second uses the actual bound BF array and raised three-form divergence,
not a guessed gamma-matrix phase. Verify all 40,888,320 matrix coefficients.

For each first jet, either the derivative index lies outside the four-form
and contributes to its exterior derivative, or it lies inside and
contributes to the divergence. Check the entire routing: 2310 exterior
terms, five per five-form, and 1320 divergence terms, eight per three-form.

Together with the preceding parameter-jet identity and c_h=-3, the flux-
derivative part of the covariant fermion gauge variation is -Mhat/2.
On dF=0 it equals BF_A^T E_A, with E_A=-div(F)/2 in the bound bosonic
kinetic normalization. This matches the intended Noether-adjoint sign:
for the odd quadratic action, its fermion Euler operator is formally
antisymmetric, so J^dagger E_psi=-(E_psi J)^dagger.

A full bosonic-background one-fermion Noether statement additionally needs
an explicit assembly of curvature and F-squared terms and their functional
variation factors. It is not the higher-fermion or full off-shell closure
problem. Do not claim that assembly merely from this one pass.
