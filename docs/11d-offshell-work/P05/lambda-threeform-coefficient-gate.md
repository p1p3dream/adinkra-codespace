# P05 three-form auxiliary coefficient gate

**2 December update:** The [bounded independent curl test](p05-lambda-threeform-curl-20261202.md) derives the coefficient \(-1/6\) from a nonzero raw \(V_{ij}\) prepotential column in the projected \(G_2\) seven at zero internal momentum. Three independent holdouts and a wrong-sign control pass. The original status below records the gap before this test; an all-prepotential reconstruction is still open.

Date: 2026-10-31. Status: source convention and an exact ambiguity control are pinned, but the `-1/6` coefficient has **not** been derived independently from the prepotential definitions. P05 remains a bounded positive control, not a complete component reconstruction.

## Printed source and exact question

The pinned [Becker, Butter, Linch III and Sengupta source, arXiv:2101.11671v3](https://arxiv.org/abs/2101.11671), PDF SHA-256 `e910579e39907a281f07cd285524fc8b0bf1d60a4eaef1251fc8ac1c1644014d`, prints in Eq. (1.5)

```text
delta_epsilon C_(a ij) = phi_ijk epsilon psi_(a)^k
  - 4i delta_(k[i) epsilon sigma_a bar(psi)_(j])^k
  - (1/6) phi_ijk epsilon sigma_a bar(lambda)^k + h.c.
```

The same paper defines `C_(a ij)` by its prepotentials in Eq. (2.2c), the four physical gravitino components in Eq. (2.6), and `lambda_i=2 barD X_i-D T_i+2i J_i` in Eq. (2.8a). Appendix C.9 defines the partial invariants `X`, `T`, `J`; appendix B defines the `G2` projectors. Eq. (4.6) prints the same `-1/6` in the dimension-one-half super-four-form component. Comparing Eqs. (1.5) and (4.6) is therefore a consistency check between two printed results, not an independent derivation.

The prepotential formula for the component 3-form is

```text
C_(alpha dot-alpha,ij)
 = (1/2)[D_alpha,barD_dot-alpha] V_ij
   - phi_ijk partial_(alpha dot-alpha) V^k
   + phi_ijk X_(alpha dot-alpha)^k.
```

To derive `-1/6` independently, the exact test must act with the four manifest supercharges on this expression, substitute the complete Eq. (2.6) and Eq. (2.8a) definitions, and reduce with appendix A spinor identities and appendix B `G2` identities. The source states that Eq. (1.5) includes a field-dependent Wess-Zumino gauge transformation, but does not print its 2-form parameter for this component. A calculation of the **curl** of the variation can avoid that missing parameter, since `d^2 Lambda_2=0`; a potential-level equality cannot. The missing implemented identity is the all-prepotential operator equation

```text
d{ (epsilon Q+bar-epsilon barQ) C_(aij)
   - phi_ijk epsilon psi_(a)^k
   + 4i delta_(k[i) epsilon sigma_a bar(psi)_(j])^k
   + c phi_ijk epsilon sigma_a bar(lambda)^k + h.c. } = 0,
```

where `c=1/6` should emerge from a nonzero exact source column and hold on independent columns. The current `scripts/offshell11/p05_four_charge_control.py` has exact 16-monomial `4D,N=1` derivative matrices and the `Omega_i` invariance of `lambda_i`, but does not construct the Eq. (2.2c) component, all four Eq. (2.6) gravitino projections, the seven-index `G2` contractions, or this curl identity. Assigning `c=1/6` in a new script and checking it against Eq. (4.6) would be circular.

## Exact definition-ambiguity control completed

The source footnote to Eq. (1.5) explicitly says the off-shell gravitini can be shifted by the gauge-invariant auxiliary `lambda_i` and that the chosen Eq. (2.6) definition places `lambda_i` in only one displayed transformation. Thus the numerical coefficient is **definition-dependent** before Eq. (2.6) is fixed. `scripts/offshell11/p05_lambda_coefficient_ambiguity.py` implements a standard oriented `G2` calibration and checks all 49 identities `phi_i{}^{jk} phi_ljk=6 delta_il` and all 343 weighted-antisymmetry identities

```text
delta_(k[i) phi_(j]){}^{kl} = -phi_(ij){}^l.
```

Under the allowed algebraic redefinition of the barred internal gravitino

```text
bar(psi)'_j{}^k = bar(psi)_j{}^k + t phi_j{}^{kl} bar(lambda)_l,
```

the explicit `bar(lambda)` coefficient changes from `-1/6` to `-1/6-4i t`. The exact choice `t=i/24` removes it, while the deliberately wrong `t=i/12` produces `+1/6`. This independently confirms the source-stated redefinition ambiguity and detects a coefficient mutation. It does **not** derive the paper's selected `-1/6` from the prepotentials. The receipt is `lambda-coefficient-ambiguity.json`, SHA-256 `1fb8bec3e8b26edcafe75271f8cc066e6aee37741522799c44a187ddab6f8251`.

## Acceptance boundary

The next valid P05 gate is one nonzero, source-derived curl coefficient followed by independent holdout columns and a wrong-`c` mutation, all using Eq. (2.2c), C.9, Eq. (2.6), Eq. (2.8a), and the same spinor/G2 conventions. If a potential-level result is sought instead, the field-dependent Wess-Zumino 2-form gauge parameter and component gauge section must also be constructed. Neither gate has been completed here. The existing four-charge control remains valid within its stated subsectors, but P05 cannot claim the physical three-form auxiliary coupling from it.
