# Gauge normalization inside the stored component convention

Date: 2026-10-28. This fixes the internal formal-polynomial gauge map. The longer primary Part I subsequently fixed the paper's brackets as unweighted; the Fourier and opposite-signature spinor conversion remain open.

For formal momentum `p` and gauge parameters `xi_a`, antisymmetric `Lambda_ab`, and spinor `epsilon`, the field-level map is

```text
K_h(xi)_ab       = p_a xi_b + p_b xi_a
K_A(Lambda)_abc  = p_a Lambda_bc - p_b Lambda_ac + p_c Lambda_ab
K_psi(epsilon)_a = p_a epsilon
```

Independent ordered entries use `a<=b` for `h`, `a<b<c` for `A`, and vector slot followed by spinor slot for `psi`. The metric diagonal has coefficient `2 p_a xi_a`. These formulas are the ones reconstructed by the component producer and the sampled closure verifier; they define the 98-column field-level gauge map in the internal import contract. The two-form gauge-for-gauge kernel is not added to the image a second time.

Equation `trans` in arXiv:0903.0259v1 prints `partial_(mu epsilon_nu)`, `partial_[mu epsilon_nu rho]`, and `partial_mu epsilon`. [Part I, arXiv:0901.3651](https://arxiv.org/abs/0901.3651), §2, PDF p. 4, explicitly defines those brackets as **unweighted**. Thus the printed free gauge formulas have the same tensor incidence and diagonal factor 2 as this internal `K` before field/parameter and Fourier rescalings. With `h_I=a h_P`, `A_I=b A_P`, `psi_I=c psi_P`, and `partial=s p`, the formal gauge parameters would be `xi_I=a s xi_P`, `Lambda_I=b s Lambda_P`, and `epsilon_I=c s epsilon_P` after the spinor basis is identified. These relations are not silently applied to the stored arrays. Part I also uses signature `(+,-,...,-)`, opposite to the stored `(-,+,...,+)` metric, and the `i` in a Fourier substitution remains a separate bridge.

The metric and form gauge images do not depend on these nonzero parameter rescalings, but exact coefficient comparison and source attribution do. The internal gauge map can be used as a formal operator while the external paper-to-array normalization remains open.
