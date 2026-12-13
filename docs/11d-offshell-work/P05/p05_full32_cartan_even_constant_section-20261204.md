# One even quadratic read with the constant transverse section

**Result.** On the saved even lift, the \((4C_2-85)\) divided-normal row has Laurent coefficient **0 at order \(-1\)** and constant coefficient **\(-1184159243713904640\)**. Thus this particular lifted generic class is not wholly in the 85 eigenspace. This is a single literal row, not regularity of the whole operator, an exclusion of an 85 component, or a test of which saturated eigenimage retains the ordinary wave.

## Constant section in the actual coefficient model

In the published raw Clifford conventions \(k=\text{word }1\), \(\ell=\text{word }6/2\), and \(p=k+\delta b\) with \(b=-2\ell=-\text{word }6\) and \(m=k\cdot b=-2\). The transverse space \(T=\langle k,b\rangle^\perp\) has the nine archived vector coordinates other than 1 and 6. Work on the gamma-traceless two-form spinor using the transposed Clifford action on the \(\lambda\) form labels, with inverse transverse metric in \(\gamma_T^\#\). The sealed \(w\) lies in \(\ker\iota_k\). Its \(u=\iota_b w\) is transverse by antisymmetry and \(\iota_k w=0\), and is gamma-traceless by the gamma trace of \(w\). Use wedge components without \(1/2\), and put
\[
 h=\frac{b\wedge u-\gamma_T^\#\wedge(\Gamma(b)^t u)/7}{m}.
\]
The gamma trace of the first term is \(\Gamma(b)^tu\). The trace of the second wedge before division by 7 is \(7\Gamma(b)^t u\): the transverse dimension is 9 and the ordinary gamma trace of \(\Gamma(b)^tu\) vanishes by anticommutation. Since the second term is fully transverse and \(b\) is null, one obtains \(\operatorname{tr}_\gamma h=0,\ \iota_kh=u,\ \iota_bh=0\). In covariant tensor notation the same formula uses \(b^\flat\). This is coefficient-only, constant and \(\operatorname{Spin}(9)\)-equivariant.

The checker verifies these identities exactly on all 1760 redundant bivector-times-linear coefficient columns. For this check it extends the formula from \(\ker\iota_k\) by projecting its input \(u\) to the transverse gamma-traceless target first, which is the identity on the sealed \(w\). It then uses the literal polynomial coefficient map to evaluate the requested jets. The archived gauge coefficients were used unchanged, decoded from their original basis labels; the prior membership rows, relative fits and volume tests were not rerun.

## Literal substitution and control

Take \(x=w-\delta h\), so \(\iota_p x=0\) identically. Write \(d=d_0+\delta d_1\). The queried divided-normal jets are
\[
 y_0=d_1w-d_0h,\qquad y_1=-d_1h.
\]
The plus correction changes \(D x/\delta\) only at order four or later and the tested quadratic factor has at most a simple pole on this compact cyclic span. Thus neither queried output coefficient depends on explicitly expanding the plus correction.

Use the existing [533-entry stencil](p05_full32_cartan_even_quadratic_gate-20261204.json), without rebuilding the operator. Exact signed substitution gives
\[
 \begin{array}{c|r|r}
 \text{input in the constant output} & \text{entries} & \text{sum}\\\hline
 y_0 &265& -8113988178526863360\\
 y_1 &268& 6929828934812958720
 \end{array}
\]
The order \(-1\) uses the same 268 pole-shift entries paired instead with \(y_0\); every queried value for that order is zero. No lower order can occur in this row. A separate receipt read checked key-for-key agreement with all 533 stored stencil entries and retallied the two sums and the pole.

For a literal representative check the recovered polynomial sums at \(e_0+e_7+e_{24}+e_{31}\) agree exactly with the archived-orbit \(w\) coordinate at \(489133622600663040\), and with its normal from the direct signed theta-contraction routine at \(-489133622600663040\). The run used 62,134 metered transitions and saved every queried jet entry. Because the read is on the actual equation image, its nonzero value is not a spurious raw gauge component. It says only that the particular generic lift has some support outside 85. Saturated block membership at null remains a separate calculation.

[Exact queried entries and controls](p05_full32_cartan_even_constant_section-20261204.json) · [Checker](../../../scripts/offshell11/p05_full32_cartan_even_constant_section.py).
