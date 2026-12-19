# Field-level gauge rank on momentum strata

Date: 2026-10-28. Scope: the P00 internal formal component map `K`, not the Euler-equation quotient, physical cohomology or supersymmetry descent.

`generic-gauge-rank.json` certifies rank 88 over `Q(p)` using the `p0` chart. Its same sparse formulas in fact determine every momentum fiber, including nonzero null momentum.

Fix any nonzero momentum `p` and choose an index `j` with `p_j != 0`. The metric map is `h_ab=p_a xi_b+p_b xi_a`. Select the 11 columns `xi_k` and the 11 rows `h_jk` for all `k`. The `h_jj` row has `2 p_j` in column `xi_j` and zero elsewhere. For `k != j`, row `h_jk` has `p_j` in column `xi_k` and only one possible extra selected-column entry, `p_k` in column `xi_j`. The selected determinant is therefore `2 p_j^11`, nonzero.

For the three-form map `A_abc=(p wedge Lambda)_abc`, select the 45 gauge columns `Lambda_ab` with `a,b != j` and the 45 field rows `A_{sort(j,a,b)}`. Each selected row has exactly one selected-column entry, `+p_j` or `-p_j` according to the sorted orientation. All other terms involve a two-form index containing `j`, outside the selected columns. The determinant is `+/- p_j^45`. Conversely `Lambda=p wedge u` is in the kernel for every vector `u`, and the ten choices `u=e_i` with `i != j` are independent because their `Lambda_{ji}` components form a diagonal `p_j` minor. Thus the three-form rank is exactly 45.

For the gravitino map `psi_{a,s}=p_a epsilon_s`, the 32 rows `psi_{j,s}` and 32 columns `epsilon_s` give the diagonal determinant `p_j^32`, so its rank is exactly 32. The blocks have disjoint row and column bases. The combined 88-pivot determinant is `+/- 2 p_j^88`, while the ten three-form gauge-for-gauge directions bound the rank above by 88. Hence

```text
rank K(p) = 88 for every p != 0; rank K(0) = 0.
```

The field-level quotient dimensions are consequently `175|320` at **every nonzero momentum**, including null momentum, and `231|352` at the origin. The null physical `128|128` module quoted elsewhere is the Euler-equation kernel modulo gauge, not this field-level quotient. The rank statement says nothing about whether all 32 supercharges descend to that quotient or close there. It does not extend the strict generic Clifford obstruction to the null fiber: the translation bilinear has rank 16 there, as separately checked in `translation-bilinear-rank.json`.
