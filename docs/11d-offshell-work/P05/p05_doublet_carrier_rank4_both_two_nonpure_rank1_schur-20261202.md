# Full rank-one normal chart: profile elimination trade-off

> **Superseded amplitude-coupled traces:** the historical emitter in this note used separate left/right amplitude factors against a common deviation factor. See the [corrected literal chart](p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic-20261202.md). The projected rank equations are unaffected; do not use historical amplitude-coupled results as tests of physical reciprocity.

**Result.** Two exact changes to the *same* localized normal chart were tested. Bilinear profile equations shrink the input, but the full symbolic split-prime elimination still fills in beyond 230,000 monomial columns in one batch. Direct Schur elimination trades three variables for a fifteenfold increase in input terms. Neither produces a saturated dimension or exclusion.

## Exact bilinear profiles

At either literal profile four-square \(P_i\), partition off its first row and column. With trailing three-square \(A\), top-right row \(r\), and \(d=\det A\), the pinned response has first coordinate \(d\). The chart already inverts this coordinate. The remaining entries are uniquely \(-r\operatorname{adj}A\), by the last three columns of \(h_i P_i=0\). The first column of the same equation then vanishes precisely when \(\det P_i=0\). Thus the eight bilinear profile equations and two scalar cofactor anchors replace the two determinant equations and eight explicit response links, scheme-theoretically before specialization. The profile lower-right determinant is not a new open condition.

The exact generator count remains 55 in 49 variables; this change lowers the term count from 2,679 to 2,361, with maximum degree five. The full symbolic split-prime input has 2,341 terms. Its elimination produced 10,000-row batches with recorded monomial counts 101,616/116,500 and 110,244/128,412 (irreducible/reducible columns). It did not produce a basis, and the calculation was not a residue census or an exclusion.

## Exact direct normal elimination

Let \(C=T^{-1}P_{L,\mathrm{mid}}\) and \(E=T^{-1}P_{R,\mathrm{mid}}\), using the two literal middle columns. The stacked graph equations transform to
\[
(x_0,x_1,0,0)^\top+C(x_2,x_3)^\top=0,
\qquad
(0,0,y_0,y_1)^\top+E(y_2,y_3)^\top=0,
\]
with \(x_0=y_0=1\). On the chosen left amplitude coordinate, \(C_{31}\) is a unit. Recover
\[
m=-C_{32}/C_{31},\quad
x_2=m x_3,\quad x_1=-x_3(C_{21}m+C_{22}),\quad
y_1=-E_{41}y_2-E_{42}y_3.
\]
Keep the other profile rows; in particular \(1+x_3(C_{11}m+C_{12})=0\) makes \(x_3\) a unit automatically. The checker retains the two first-cofactor anchors, the signed incidence, and the scale and right-correction unit equations. No right amplitude nonzero condition is added. The normal coordinates are reconstructed, not fixed to a slice.

This version has 52 generators in 46 variables, but maximum degree rises to ten and the term count grows to 40,105. Expansion of the remaining correction system overwhelms the modest variable reduction. The original exact sparse run has still returned no basis. The precise blocker remains Gröbner fill-in on the joint correction and amplitude ideal, not missing profile equations or a failure to impose the units. A better next step would preserve the small Schur block in a blockwise elimination, rather than expanding it into the residual polynomial ring.

[Replay and full-chart emitters](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_schur.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_schur-20261202.json).
