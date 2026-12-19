# The 330 spinor-trace constraint annihilates its own parent map

Let `A` be a four-form-valued scalar superfield and let `B^{abcd}_{αβ}=(CΓ^{abcd})_{αβ}` in the pinned derivative-label convention. For every four-form index tuple, `B^{abcd}` is skew in its two derivative labels. The strict grade-two parent operator is

```text
L330(A) = Σ_{abcd} Σ_{α<β} B^{abcd}_{αβ} W(D_α ∧ D_β) A_{abcd},
W(D_α ∧ D_β) = D_α D_β - g_{αβ}(p).
```

The proposed first-derivative spinor equation was

```text
T_α(A) = Σ_{abcd,β} B^{abcd}_{αβ} D_β A_{abcd}.
```

Since the gamma coefficients are constant and the Clifford pairing `g_{αβ}(p)` is symmetric, ordered derivative terms pair exactly:

```text
Σ_α D_α T_α(A)
 = Σ_{abcd,α<β} B^{abcd}_{αβ}(D_αD_β-D_βD_α)A_{abcd}
 = 2 Σ_{abcd,α<β} B^{abcd}_{αβ}(D_αD_β-g_{αβ})A_{abcd}
 = 2 L330(A).
```

This is a polynomial operator identity at every momentum, not a null-fiber inference. The coefficient order is the same as in the sealed `L330` definition. Thus `ker T ⊂ ker L330`. Imposing `T(A)=0` forces `Fhat L330(A)=0`, even before the old `M_sigma,N_old` source constraints. The proposed spinor32 equation therefore cannot retain the physical scalar or any other nonzero image of this parent. This excludes **only this exact full spinor trace**; a gamma-traceless 320 projection, another target irrep, coupled equations or a changed parent map are not covered.

The [exact coefficient receipt](../results/direct_splitting_fourform330_d1_20261031/factorization.json), SHA-256 `37ec4df63072c6927c8fb60bf78e1f527b1bb55445300a5faeac8afc0ec133dc`, checks skewness and the ordered-word factor two on representatives of all four null Spin(9) branches, including both coefficients of the split `p²` parameter. A symmetric-coefficient mutation produces a nonzero Clifford scalar term. The [independent all-330 audit](../results/direct_splitting_fourform330_d1_20261031/factorization_independent_audit.json), SHA-256 `ccc1ffaafc3fc690519531ee809dad584e3e7ae57785785a9165559644498259`, uses genuine antisymmetrized four-gamma matrices in the split frame. It checks all 330 four-form coefficients, all 11 Lorentz generators of the Clifford pairing, 163,680 ordered-pair coefficient cells, and nonzero plus symmetric-mutation controls. It confirms the factor two and full polynomial identity.

As a separate consistency check, the full four-copy `84_p/N3` null-source construction has an exact one-dimensional `T` kernel. Its primitive combination `(-61,357,40,210)` gives **zero entire `L330` N3 output symbol**, not merely zero scalar projection. The [null action receipt](../results/direct_splitting_fourform330_d1_20261031/84p_n3_action.json) has SHA-256 `f43b5da631f86da6e4c8d35426a2a2d5ceeeadf75d1d388b07efd8b0662a722b`; the [zero-image receipt](../results/direct_splitting_fourform330_d1_20261031/84p_n3_scalar.json) has SHA-256 `ccff505fbc5dba49a2b30d5cc92a95380560df1a19b4d9c6c8d7635b9d3fd8ca`. These computations are not needed for the global identity, but they independently expose the attempted constraint's failure on the only displayed surviving low-type line. The earlier leading-screen note is subordinate to this exact factorization.
