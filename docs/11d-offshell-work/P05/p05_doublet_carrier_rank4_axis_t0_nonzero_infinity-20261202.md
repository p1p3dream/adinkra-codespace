# Leading units at the seven nonzero axis infinity directions

The seven nonzero \(Z\)-directions contribute pole order **12,908** and leading product **11** to the raw \(g_4\) norm over \(\mathbb F_{13}(b)\). For \(g_5\) they contribute order **14,427** and leading product **4**. The \(Z=0\) direction is **not** included in either result.

## Hensel model and the normalized leading algebra

Set \(w=1/t,\ Z=wz\), where \(x_1=12+t,\ x_2=b,\ x_3=z\). The monic infinity equation has reduction
\[
 Z(Z+6)(Z^2-3Z+1)(Z^4-4Z^2+5Z+4).
\]
The checker verifies this factorization and square-freeness directly from the archived axis polynomial. Each nonzero residue \(\xi\) therefore gives a unique branch \(Z(w)\) over its constant residue field extended by \(b\). The normalized left normal is \((w,1+12w,wb,Z(w))\), with residue \((0,1,0,\xi)\).

Use the right variable \(L=\ell-A=4y_1+5y_2\), not the Laurent translate \(\ell\), to compute the leading quartic algebra. Each literal profile has two left columns, so after normalization its removed factor is \(w^{-2}\). The resultant leading coefficient and recovery linear form in the translated coordinate consequently have removed weights \(w^{-8}\) and \(w^{-4}\), respectively. Over each residue field the leading resultant \(E_0(L)\) still has degree four, its leading coefficient \(a_0\) is nonzero, and \(\lambda_{1,0}\) is a unit in the monic profile algebra. Thus both the degree-four algebra and right-coordinate recovery extend over the \(w\)-adic base. This only uses the square-free **axis** infinity polynomial; no splitting of the right-profile quartic is needed.

With \(s=4a^2\lambda_1\), the leading coefficient of \(w^{20}s\) is
\[
 s_0=4a_0^2\lambda_{1,0}.
\]
The normalized literal H polynomials on this algebra have removed left weights \(w^{-41}\) and \(w^{-62}\). Denote their actual leading coefficients by \(D_0,Q_0\). These, \(s_0\), and the profile algebra in this leading calculation are independent of \(b\): the free coordinate appears as \(wb\) in the normalized left normal.

## Exact \(g_4\) and \(g_5\) leading terms

In the fraction-free frame the two H tests scale by \(s^{21}\) and \(s^{32}\). The first left test is the negative determinant of multiplication by \(D\) in the quartic. The shift from \(\ell\) to \(L\) has determinant one in the basis, so it does not change this norm. Its possible leading \(w^{-1844}\) coefficient is
\[
 -\operatorname{N}(s_0)^{21}\operatorname{N}(D_0),\qquad
 1844=4\cdot41+4\cdot21\cdot20 .
\]
All three residue-field coefficients are nonzero, so these are the exact pole orders, not weight upper bounds.

For the second test, factor multiplication by \(s^{21}\) out of all four columns. The \(Q\) column then carries \(s^{11}\). The change from the ordinary quartic basis to \(u=a\ell\) contributes \(a^{-3}\), including both the ambient basis determinant \(a^6\) and the first three columns' factor \(a^3\). The Laurent shift \(L=\ell-A\) is triangular and determinant one on those three columns. The possible leading coefficient is therefore
\[
 -a_0^{-3}\operatorname{N}(s_0)^{21}
    \det[\,D_0,\ LD_0,\ L^2D_0,\ s_0^{11}Q_0\,] .
\]
Its weight is \(2061=3\cdot41+62+11\cdot20+4\cdot21\cdot20-3\cdot8\). This coefficient is also nonzero in all three fields.

| Nonzero infinity factor | \(g_4\) pole per branch | \(g_4\) leading norm to \(\mathbb F_{13}\) | \(g_5\) pole per branch | \(g_5\) leading norm |
|---|---:|---:|---:|---:|
| \(Z+6\) | 1,844 | 5 | 2,061 | 2 |
| \(Z^2-3Z+1\) | 1,844 | 11 | 2,061 | 11 |
| \(Z^4-4Z^2+5Z+4\) | 1,844 | 8 | 2,061 | 12 |
| Product, with the degrees counted | **12,908** | **11** | **14,427** | **4** |

All determinants in this calculation are on the explicit degree-four leading profile algebras. The checker also verifies that the computed leading coefficients agree, factor by factor, with the top forms of both previously materialized \(b=9\) polynomials. Those saved coefficients are controls only; the generic proof comes from the exact residue-field computations and the Hensel model above.

None of the denominators introduced on these seven branches vanishes as a function of \(b\): the leading coefficients of the quartic and the lambda-unit test lie in the constant residue fields. This says nothing about the \(Z=0\) branch, finite-axis rank/scale boundaries or exceptional parameters from a global saturated eliminant. No solver was started.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_t0_nonzero_infinity.py) · [Receipt](p05_doublet_carrier_rank4_axis_t0_nonzero_infinity-20261202.json).
