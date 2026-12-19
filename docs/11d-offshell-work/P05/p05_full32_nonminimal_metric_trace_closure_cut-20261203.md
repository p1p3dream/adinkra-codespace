# Lorentz trace fills the first saved closure row

**Result:** The first saved closure row is nonzero on the zero-top compact joint-cubic space. A Lorentz trace cochain fills the row with the pinned top unchanged. This gives a point in the required affine slice, not a solution of the full closure equations.

Use \(F=\lambda_{\rm sp}y_6\) and the closure convention in the [first closure note](p05_full32_nonminimal_metric_first_closure_localization-20261203.md). Let \(L\) evaluate a degree-six tensor at the archived active pure point \(\lambda=e_{16}+i e_{18}\), spectator dual to label 16, and the theta word \((1,2,4,7,14,31)\). Every \(M_kY_5\) has zero coefficient there: the literal wedge at that point uses only labels 16 and 18, neither in the word.

Take \(y_\eta=\Phi_0(\eta)\), the zero-momentum Lorentz trace antifield cochain, with diagonal dual seed \((-1,1,\ldots,1)\) in the Majorana convention. Equivariance of \(\Phi_0\) makes this a Lorentz scalar and the zero-momentum chain identity gives \(q_0y_\eta=0\). If \(\Theta_{\rm act}\) is the active part of the theta-spectator contraction, define
\[
Z^\eta=\Theta_{\rm act}y_\eta,\qquad q_0 Z^\eta=\lambda_{\rm sp,act}y_\eta.
\]
The contraction is compact invariant. The weight-zero trace cochain has ten lambda/theta slots, so it has five radical labels in total. The added theta is active, leaving at most five radical theta labels and hence zero six-radical pinned top. Under a null raiser the active theta coordinate is fixed, and the active-label dual spectator moves into the radical-label half, which is killed by every raiser. Thus any product of two raisers kills \(Z^\eta\). This places the correction in the same compact joint-cubic space for all nine directions.

The [receipt](p05_full32_nonminimal_metric_trace_closure_cut-20261203.json) evaluates the trace coefficient in the same unnormalized Gaussian arithmetic as the archived transverse input. The trace numerator is \(1264275180748800\) (residue \(59260\) modulo \(65521\)); the bound transverse numerator is \(-5057100722995200\). Their raw ratio is \(-4\). With the archived Euler factor \(-1/16\) on the unrescaled \(\ell\) column, this gives
\[
Z_7=\tfrac14 Z^\eta,\quad Y_5=0,\qquad
{\rm top}(Z_7)=0,\qquad L(q_0Z_7+M_kY_5)=L(F).
\]
Independently of source scaling, the multiplier is \(L(F)/L(q_0 Z^\eta)\). The trace contribution has no radical spectator output, and the calculation does not impose the remaining closure rows. It establishes that this particular functional is not an obstruction; the global compact polynomial closure and the subsequent Euler-image test remain open.

Checker: p05_full32_nonminimal_metric_trace_closure_cut.py.
