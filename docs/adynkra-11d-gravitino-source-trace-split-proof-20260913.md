# Gamma trace does not explain the bounded source mismatch

The source-point payload is reused unchanged. All 11264 real Clifford
transpose entries satisfy Gamma_a^T=eta_a Gamma_a. The signed-permutation
implementation then computes M Gamma_lower, forms M P with
P_mu^nu=delta_mu^nu-Gamma_mu Gamma^nu/11, and verifies all 4602880 gamma
trace coefficients of M P vanish, for all candidates and the target.

Exact coefficient/augmented rank pairs at the same F_65521 point are:

- Full 352-component input: (2,3), reproducing the previous result.
- Gamma-traceless 320-component input: (2,3).
- Gamma-trace 32-component input: (2,2).

The failure of the literal three-shape ansatz persists on the gamma-
traceless sector. It is therefore not explained solely by a relative
normalization of the spinor trace. The trace-sector fit is a point result,
not a global source identity or a physical-state polarization theorem.
A finite-momentum on-shell quotient was not imposed.

All four validation modes pass with zero implementation/projector residuals.
Normal execution took 0.273091s and replay 0.265679s. Payload SHA256:
4ce25d5879368f20fb1ea05180739cc6681f65a46495a463b72526b90a3b385a.

This narrows the comparison problem to the remaining convention and gauge-
representative questions. It does not distinguish between them, prove that
a particular source homotopy exists, or invalidate the published result.
It supplies no scalar-U irreducibility or universal-parent theorem.
