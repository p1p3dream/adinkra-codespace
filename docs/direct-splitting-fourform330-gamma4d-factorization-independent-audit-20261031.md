# The tied first-D spinor constraint annihilates the strict four-form scalar map

Date: 2026-10-31. For each exterior four-form basis label `I`, let `B^I_ab=(C Gamma^I)_ab`, with the same external index variance and normalization in both maps. Each `B^I` is skew in its spinor indices. Define

```text
T_a(A) = sum_(I,b) B^I_ab D_b A_I,
L330(A) = sum_(I,a<b) B^I_ab W(D_a wedge D_b) A_I,
W(D_a wedge D_b) = (D_a D_b - D_b D_a)/2.
```

The coefficients `B^I_ab` are constant in superspace, so `D_a` does not differentiate them. For any momentum, `{D_a,D_b}=2G_ab(p)` with `G` symmetric. Pairing `(a,b)` and `(b,a)` gives the exact operator identity

```text
sum_a D_a T_a(A)
  = sum_(I,a<b) B^I_ab (D_a D_b - D_b D_a) A_I
  = 2 L330(A).
```

Equivalently `W(D_a wedge D_b)=D_aD_b-G_ab(p)` for `a<b`; each contraction `sum_(a,b) B^I_ab G_ab` vanishes by skew versus symmetric variance. The factor two is for the displayed upper-pair convention. If `L330` is written with an all-ordered Einstein sum, the corresponding factor is one. The kernel inclusion is independent of that convention.

The [primary identity receipt](../results/direct_splitting_fourform330_d1_20261031/factorization.json) checks four null-frame polarization branches and a symmetric mutation. The [independent audit](../results/direct_splitting_fourform330_d1_20261031/factorization_independent_audit.json) reconstructs the **antisymmetrized** `Gamma_[abcd]` for all 330 coordinate four-forms. This matters because the archived gamma frame is split and a naive ordered product is not the exterior gamma when the two null legs occur together. All 330 bilinears are skew; all eleven momentum-pairing matrices are symmetric; all 330×496 = 163,680 ordered spinor-pair coefficients satisfy the factor-two identity. A nonzero coordinate canary has `24B_(28,31)=-24` and ordered divergence coefficient `-48` for form `(0,1,2,3)`. A symmetric off-diagonal mutation yields a nonzero momentum anticommutator, as required.

Hence `T(A)=0` implies `L330(A)=0` over the full polynomial momentum ring, before null specialization, old `C_sigma` constraints, or `Fhat`. In particular `Fhat L330(ker T)=0`. The bounded `84_p/N3` null-frame kernel and its zero scalar-symbol output are consistency checks, not needed for this theorem. This result excludes a retained scalar from the **specific tied 32-spinor first-D kernel**, not from the unrestricted strict 330 parent, the other `320/1408/3520/5280` derivative projections, mixed parents, or altered scalar maps.
