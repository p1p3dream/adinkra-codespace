# Conditional first-order BF normalization ratio

Date: 2026-10-28. **Superseded as a physical candidate.** This is an algebraic consistency calculation under assumptions now known not to match the longer primary source: Part I of arXiv:0901.3651 explicitly uses unweighted brackets and signature `(+,-,...,-)`, opposite to the stored gamma payload. Retained only as a record of the assumption test, not a certified paper-to-payload adapter. The corrected signature-aware scalar equations are in `source-signature-adapter.md`.

The first-order deformation in arXiv:0903.0259v1 prints `i k_bar/4 h*^{mu nu} bar(xi) gamma_mu psi_nu` in `s1hpsi` and `-3 k_tilde A*^{mu nu rho} bar(xi) gamma_mu nu psi_rho` in `9`. Take symmetric and antisymmetric antifield projections with **unit-weight** brackets, use the same lowered gamma/charge bilinear and Grassmann order as the internal arrays, and set `k_bar=1` on the branch `solntr2`.

Under those assumptions, the printed linearized variations have tensor coefficients

```text
delta h_P,ab  = (i/8) [gamma_a psi_b + gamma_b psi_a]
delta A_P,abc = -k_tilde [gamma_ab psi_c - gamma_ac psi_b + gamma_bc psi_a]
```

The stored BF block uses coefficients `+1` on the metric bracket and `-1` on the three-form bracket. Write internal fields as `h_I = a h_P`, `A_I = b A_P`; the common spinor and supersymmetry-parameter rescalings cancel in their ratio. Matching both BF blocks would require

```text
b/a = i / (8 k_tilde) = +/- 1/sqrt(2)
```

for the paper's `k_tilde = +/- i sqrt(2)/8`, with the sign following the chosen branch. This is a **necessary conditional ratio**, not an independently established field redefinition. It assumes the standard symmetric/antisymmetric antifield functional-derivative projection; a different normalization of independent tensor entries changes the factor. Changing bracket weights, gamma index placement, charge orientation or Grassmann order also changes the calculation. It says nothing yet about the six_FB gravitino law, the Fourier derivative phase, the Euler action or nonlinear completion. A genuine bridge must verify those terms and exact representative coefficients before P00 promotion.
