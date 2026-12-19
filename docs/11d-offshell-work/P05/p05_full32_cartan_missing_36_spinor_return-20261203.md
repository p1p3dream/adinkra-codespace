# The length-one 36 has a null return to the existing spinor

The literal charge image of the count-five 36 returns only to the already present count-four scalar-family spinor in null cohomology. No 128 or 432 is forced. For the fixed length-one lift, all three parameter-residue channels have genuine null primitives.

## Return fixed by the diagonal rotation

Let \(A(a)\) be the matrix sending the physical charge label \(i\) to the old spinor coefficient \(A_i a\), and let \(F_a\) be the corrected rotation on that old spinor into the existing scalar-family spinor. On the diagonal the antisymmetric field output vanishes, while the scalar output is \(g(a,a)\omega_s/9\). Commuting \(R_i\) past \(N'_a\) gives
\[
 F_a A(a)=\tfrac19g(a,a)\operatorname{Id}.
\]
Choose the nine independent nonisotropic vectors \(e_0,e_0+e_a\) for \(a=1,\ldots,8\). In the saved physical charge convention all nine gamma determinants are exactly one. Their inverses fix \(F_a\); extending linearly satisfies the polarized symmetric identity on all ordered vector and charge labels. The resulting return is
\[
 C_i(a,b)=\tfrac12(F_aA_i b-F_bA_i a).
\]
The proof uses the sealed identities for \(R_i\omega_v\), the scalar and 44 components of \(N'\omega_v\), and \([N',R_i]=0\) at null. It does not assume the missing 36 is a boundary or infer new spinor types from its dimension.

## Actual parameter residue

Reconstruct \(v\) from the [first Bockstein](p05_full32_cartan_missing_36_first_bockstein-20261203.md) and use the actual stored scalar-family \(p_s(0)\), converting its metric-dual packed label to the physical spinor convention before applying \(C_i\). Test the literal \(Z_0=R_iv+C_ip_s(0)\) in ghost two, count two.

| Channel | Incoming rank before / after appending modulo the good prime | Genuine null primitive support |
|---|---:|---:|
| 16 | 11 / 11 | 2,716 |
| 128 | 21 / 21 | 14,848 |
| 432 | 20 / 20 | 28,744 |

The trace-dual Casimir projectors have the stated ranks and commute with the compact action. Each source panel is matched to its character dimension and checked over the rationals on the dense orbit. The three boundary claims are exact rational equalities \(d_0r=Z_0\), not consequences of equal modular ranks. This note concerns the null calculation only.

[Receipt](p05_full32_cartan_missing_36_spinor_return-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_missing_36_spinor_return.py).
