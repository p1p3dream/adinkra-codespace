# P05: the cubic Euler-dressed auxiliary section fails the origin Ward/bracket test

The [Euler-dressed proposal](six-euler-dressed-forward-control-20261202.md) has favourable forward ranks at any fixed nonzero pure time and vanishes on the ordinary null boson waves. Neither fact is a closure result. The first two nontrivial Taylor coefficients of a regular Ward-compatible completion are already inconsistent for the specified cubic section, even if the auxiliary-only transformations are left arbitrary.

## Fixed assumptions and Ward orders

Take \(p=t e_0\) in the unchanged old gauge quotient for \(t\ne0\), with \(B\) and \(F\) the 44 ordinary bosonic and 80 ordinary fermionic coordinates. No quotient at \(t=0\) is taken. Let \(X,Y\) be new bosonic and fermionic variables on the resulting ray quotient; \(Y\) can include any number of copies of the independent algebraic dual spinor pair. Work in stationary coordinates in which the quadratic action is Schur-diagonal between the old and algebraic sectors, with nondegenerate auxiliary Hessians at zero. Keep the ordinary wave identification and the leading old boson arrows fixed. In these coordinates,
\[
 K_B=t^2(\widehat K_B+O(t)),\quad K_F=t(\widehat K_F+O(t)),\qquad
 K_X(0),K_Y(0)\text{ invertible}.
\]
The ranks of the leading old Euler operators on the actual quotient are 44 and 80. This is compatible with indefinite auxiliary pairings. No sign definiteness is assumed.

Write \(f_i\) and \(b_i\) for the full even-to-odd and odd-to-even charge blocks, with target then source as subscripts. On the stationary ordinary boson section the specified rows are
\[
 f_{i;F B}=t F_i+O(t^2),\qquad f_{i;Y B}=O(t^3).
\]
In particular \((\delta\eta,\delta\lambda)=(a_i K_C,0)\) on that section is included; \(\delta\lambda\) on auxiliary fields need not vanish. Cubic ordinary rows in the dual slot are also allowed. The cubic order follows from \(a_i K_C=p^2a_i\), by \(d_p\iota_p+\iota_p d_p=p^2\); the row \(a_i\) factors through \(d_p\).

The mixed Ward identity is \(K_{\rm even}b_i=\pm f_i^\dagger K_{\rm odd}\), with the formal opposite-momentum adjoint and the appropriate parity convention. Only its orders are needed. Its \(X,F\) block forces \(b_{i;X F}=t D_i+O(t^2)\) because \(f_{i;F X}\) is regular and \(K_X(0)\) is invertible. Its \(B,Y\) block permits the intended \(b_{i;B Y}=O(t)\), the order of the adjoint Euler term. This latter block alone does not force a pole. The contradiction comes from imposing the simultaneous charge brackets as well.

## Exact leading-coefficient contradiction

The mixed even bracket from \(B\) to \(X\) is zero, since translation acts diagonally. The \(Y\) intermediate contributes only at degree at least three, so at degree two the bracket forces
\[
 D_i F_j + D_j F_i=0\qquad (0\le i\le j<8).
\]
This determines a linear test separately for each row of \(X\), irrespective of how many auxiliary bosons are available. With the literal \(F_i\), the matrix has 1,584 rows and 640 columns over \(\mathbf Q(i)\). Each split prime 1009 and 1013 gives rank 630; an exact ten-dimensional kernel basis is verified. Evaluation at each of the eight charge slots has rank 10. Consequently every \(D_i\) has rank at most 10, even with arbitrarily many finite auxiliary rows.

The diagonal odd bracket on \(F\), at degree one, instead requires
\[
 F_i\,b_{i;B F}(0) + f_{i;F X}(0)\,D_i = 4 I_{80}.
\]
The old charge Gram is \(4 I_8\) at \(e_0\). The first summand has rank at most 44, even if its return is freely changed. The second therefore needs rank at least 36, but has rank at most 10. The left side has rank at most 54, against 80 required, for every charge. The contradiction uses neither the native Dirac action nor a trivial choice of charge on the new dual spinor. No reciprocal fit or change of simple-module basis can repair these Taylor coefficients under the stated hypotheses.

## Precise scope and next gate

This rules out the fixed cubic stationary section with regular charge coefficients and regular algebraic Hessians, not all higher-order sections. With the same Hessians and regularity, the Ward block \(B,Y\) forbids degree below two for new ordinary odd rows. A genuinely new **quadratic** row in that section would change the mixed condition: writing \(E_i\) for its degree-two coefficient and \(P_i=b_{i;X Y}(0)\), its additional term is \(P_iE_j+P_jE_i\). The required rank 36 of \(D_i\) forces at least 36 independent stacked \(D\)-row tuples. Since the old condition kernel has only ten dimensions, any such quadratic mechanism must supply rank at least **26** in the concatenated mixed residual across the 36 charge pairs. This is a necessary screen for a specified quadratic row, not a field count or existence result. A singular auxiliary Hessian, a singular reciprocal map, a changed ray gauge quotient or a change to the leading old arrows also falls outside the result. No claim is made that a pole would be sufficient.

Only the origin coefficients needed for this decision were checked. The previous forward and wave ranks were not rerun. [Checker](../../../scripts/offshell11/p05_doublet_euler_dressed_ward.py) and [receipt](p05_doublet_euler_dressed_ward-20261202.json). Receipt SHA-256: 3942a929bd4b52c53b8bc96c530be1b943abdbb8c1a8a006eae753e92b550923 (byte-identical local replay).
