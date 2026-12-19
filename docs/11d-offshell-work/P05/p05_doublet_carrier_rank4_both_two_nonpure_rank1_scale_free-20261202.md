# Fixed U rank-one chart: eliminate both scales before the basis computation

> **Superseded amplitude-coupled traces:** the historical emitter in this note used separate left/right amplitude factors against a common deviation factor. See the [corrected literal chart](p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic-20261202.md). The projected rank equations are unaffected; do not use historical amplitude-coupled results as tests of physical reciprocity.

This is the first-four H-TN pivot, literal row-5 right correction unit, and first-left amplitude coordinate. All six normal coordinates still vary. The localized scale elimination below was applied to the actual literal matrices, not to generic placeholder columns. The other projected-row pivots and expanded amplitude fibres are not computed here.

With the two independent fixed-block solves \(U v_i=-V_i\), put \(e_i=Z_i+Wv_i\). At row 5 define \(X=-e_L[5]\), \(Y=e_R[5]\) in literal row numbering. For
\[
 R=Yv_L+Xv_R,\qquad K=(X\Lambda_L,Y\Lambda_R),\qquad
 \alpha=R_1,\quad \kappa=K_1,
\]
the exact localized ideal is given by the seven other projected rows \(Y e_L+X e_R=0\) and the three comparisons \(\kappa R_j-\alpha K_j=0\), \(j=2,3,4\). Invert \(X,Y,\alpha,\kappa\) with the profile, joined graph and fixed \(U\) units. Row 5 and the first amplitude comparison vanish by construction. The unique recovery is
\[
 t_L=1,\qquad t_R=X/Y,\qquad s_R=\alpha/\kappa,\qquad s_L=(X/Y)(\alpha/\kappa).
\]
In particular, the common product is \(\alpha/(Y\Lambda_{L,1})\), a unit. Conversely the actual solved equations imply all these minors, so the scale-free system is isomorphic to the same localized incidence, not just necessary or valid on a generic slice.

The generated exact input uses 76 generators, 70 variables, maximum degree five and 3,074 terms. The extra variables are uniquely defined scalar and literal-amplitude entries to avoid expanding the cross products. No \(\rho\) or \(\omega\) remains in the basis calculation. The split-prime diagnostic nevertheless reached a 10,000-row batch with 255,322 irreducible and 144,617 reducible monomial columns before returning any basis. The exact run has not produced a basis either. This isolates the obstacle to the coupled projected and amplitude-minor normal equations even after removing both scales. It is not evidence for a characteristic-zero exclusion, and no dimension or candidate is claimed.

[Replay and emitter](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_scale_free.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_scale_free-20261202.json).
