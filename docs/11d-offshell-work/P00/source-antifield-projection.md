# Ordered source antifields versus independent stored coordinates

Date: 2026-10-28. Scope: free bosonic Euler normalization only. This is an inference from the printed action and source antifield equations under the standard ordered-index pairing, not a full BV antibracket or fermionic Euler conversion.

[Part I](https://arxiv.org/abs/0901.3651), §2, Eq. (f8a), prints

```text
delta h*^{ab} = 2 H^{ab},
delta A*^{abc} = (1/3!) partial_d F^{abcd}.
```

The frozen field basis instead stores only `a<=b` and `a<b<c`. For a symmetric coordinate `h_ab`, an independent off-diagonal variation appears twice in an ordered tensor contraction, while a diagonal variation appears once. For an antisymmetric `A_abc`, every independent sorted variation appears in six permutations. Thus, with the standard ordered-index pairing,

```text
E_independent,h(ab) = (1 if a=b else 2) * delta h*^{ab},
E_independent,A(abc) = 6 * delta A*^{abc}.
```

The complete direct-action Hessian receipts establish `E_independent,h = KB_h h` and `E_independent,A = -KB_A A` at formal `partial=p`, before Fourier or field scaling. Consequently the printed ordered antifield equations correspond to

```text
delta h*^{ab} = (KB_h h)_(ab) / (1 if a=b else 2),
delta A*^{abc} = -(KB_A A)_(abc) / 6.
```

This accounts for the metric row's diagonal/off-diagonal factor and the three-form `1/3!` in source Eq. (f8a). [Part II](https://arxiv.org/abs/0901.3954), Eq. (3frs14a), separately prints `delta psi*^mu=-i partial_rho bar(psi)_lambda gamma^{rho lambda mu}` and declares the Rarita-Schwinger antifield purely imaginary. `source-fermion-antifield-v1.json` columnizes that **printed row-spinor operator** in the chosen gamma/bar realization and compares all 1,362,944 coefficients: after factoring `-i`, it equals stored `KF`. This uses the exact antisymmetry of 990 `C gamma^3` spinor blocks.

The free Grassmann variational sign can also be reconciled without guessing. In this basis the printed kinetic term is `S_psi=(i/2) integral psi_A K^mu_AB partial_mu psi_B`, with each `K^mu` symmetric, as checked by the frozen tensor. Varying both odd fields, integrating the second term by parts, and moving the odd variation to the **left** gives `delta S_psi=integral delta psi_A (i K^mu_AB partial_mu psi_B)`. Moving that same variation to the **right** introduces one odd swap and yields `delta S_psi=integral (-i K^mu_AB partial_mu psi_B) delta psi_A`. The printed antifield operator is exactly the latter right-derivative coefficient. This resolves the free left/right sign at the formal operator level; it does not establish the complete BV antibracket rule or the reality of the purely imaginary antifield. Fourier, field/parameter scaling and Euler-homotopy normalization still remain for a full physical join.
