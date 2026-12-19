# Three left equations, exact localization, and the coefficient blocker

The chosen rank-three chart is now encoded by only \(R,g_4,g_5\), with an explicit inverse-witness equation imposing the recovered-sheet and left Jacobian units. It is a finite reduced open by the Jacobian condition. Its **global length and separating eliminant were not computed**. A bounded three-output coefficient-expansion probe hit growth during the lambda-inverse/right-recovery arithmetic, before producing a left polynomial for elimination.

## Exact elimination of the three redundant equations

In the monic quartic algebra, write \(D=D_H\) and \(Q=Q_H\). After inverting the chosen pivot \(\delta\), the four vectors \(1,D,\ell D,\ell^2D\) form a basis. Let \(e\) and \(\sigma\) take the first and last coordinates in that basis, respectively, and put \(u=e(\ell)\). As an equality on the localized ring,
\[
 e(\ell a)=u\,e(a)+(g_4/\delta)\,\sigma(a).
\]
Indeed, multiplication by \(\ell\) sends the middle two basis vectors to the next basis vectors, and the first coordinate of \(\ell^3D\) is \(g_4/\delta\). Also \(\delta e(Q)=g_5\). This proves the recurrence
\[
 g_{j+1}=u\,g_j+g_4\,\sigma(\ell^{j-5}Q),\qquad j=5,6,7.
\]
It is a scheme-level redundancy with no split-quartic or reduced-ring hypothesis. Hence the five bordered minors generate \((g_4,g_5)\) after localizing by \(\delta\); together with the axis equation, the exact left ideal is \((R,g_4,g_5)\).

## Actual unit equations

The pruned circuit keeps the three equation outputs, with only the leading-coefficient and lambda-norm inverses in their dependency cone. The full open circuit adds unique recovered-sheet values \(y_1,y_2,\ell\). It computes
\[
 W=\operatorname{lc}(E)\,\operatorname{N}(\lambda_1)\,\delta\,
     x_3h_{L,4}h_{R,4}\det(T)w_1w_2w_3w_4\,
     \det\frac{\partial(R,g_4,g_5)}{\partial(x_1,x_2,x_3)} .
\]
The emitted ideal has the three equations and **\(vW-1=0\)**, where \(v\) is an inverse witness. Arithmetic at the leading-coefficient, lambda-norm and rank-pivot inverses is on that specified open. The actual numerical test on the marked residue gives a left Jacobian determinant \(11\bmod13\) in the order \(R,g_4,g_5\), and \(W=6\bmod13\); all four equations including the inverse witness replay to zero.

The graph, scale and profile-response units are tested on the recovered sheet only. The original quartic-leading and norm failures, alternate rank pivots and left infinity remain outside this count. In particular a single good sheet can survive on the norm boundary if a different profile sheet makes the norm zero. No count of such points is inferred from the open ideal.

## Measured coefficient arithmetic, before any basis

The reduced three-equation dependency cone has 32,762 scalar nodes, with two nonconstant inverse gates. In the bounded probe the inputs were expanded over the **ambient** split-prime field \(\mathbb F_{13}(x_1,x_2,x_3)\), with exact polynomial division for cancellation of the two denominator factors. This was a coefficient materialization test, not a second solver run and not arithmetic modulo the relation \(R\). The independently executable measurement used a 35-second target and a 12,000-term cap; it finished the current arithmetic step before checking the cap.

The probe reached 4,574 nodes, in the lambda reciprocal/right recovery, with leading-coefficient and lambda-numerator factors of degrees 8 and 24 and term counts 158 and 2,688. Peak numerator size was 7,205 terms at degree 34. The last multiplication had a degree-31 numerator with 5,524 terms and one remaining lambda denominator. Neither \(g_4\) nor \(g_5\) was materialized. There was no finite-basis run, multiplication-by-separator matrix or separability result; no global length is claimed. This identifies expansion of localized rational coefficients, not the five redundant-minor formulas, as the next computational bottleneck.

A follow-up can preserve the same units while avoiding this early rational expansion: use a scaled monic quartic coordinate, polynomial homogeneous right-normal numerators, and unit-preserving outputs reduced over \(R\) first. Any change of the three-square rank frame must be justified on the overlap before counting. No such alternative coefficient run was started here.

[Checker and circuit emitter](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_t0_three_equations.py) · [Receipt](p05_doublet_carrier_rank4_axis_t0_three_equations-20261202.json) · [Bounded probe](p05_doublet_carrier_rank4_axis_t0_three_equations-20261202.probe.json) · [Localized system circuit](p05_doublet_carrier_rank4_axis_t0_three_equations-20261202.circuit.json).
