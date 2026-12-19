# Signed omega anchor and the first induced gaugino curvature

2 December 2026. The bounded mixed coefficient **passes** after vector auxiliary elimination. This compares the one prescribed linear term, not a complete normal wave or a direct off-shell supersymmetry law between hyper and vector fields.

## Native charge calculation, before the ordinary mixed input

Let \(E\) be the eight real charge labels of the saved slice. The internal operators \(J_{\rm int}=\Gamma_5\Gamma_6\) and \(K_{\rm int}=\Gamma_5\Gamma_7\Gamma_9\) restrict to it. They anticommute and square to \(-1\). Take \(L\) the positive-\(i\) eigenspace basis of \(J_{\rm int}\), and use \((L,K_{\rm int}L)\) as the harmonic isospin frame. The five charge forms pull back to
\[
 E^{\mathsf T}C\Gamma_m E\ \longmapsto\ 
 \begin{pmatrix}0&B_m\\-B_m&0\end{pmatrix},\qquad B_m^{\mathsf T}=-B_m .
\]
Multiplying the old five gamma generators by \(J_{\rm int}\) gives the opposite-sign five-dimensional Clifford matrices on both isospin blocks. The checker imposes volume \(+1\) and checks that the same antisymmetric spin pairing \(J\) gives \(B_m=iJ\Gamma^{\rm native}_m\) for all five directions, in the [Kuzenko and Linch conventions](https://arxiv.org/pdf/hep-th/0507176v5).

Write a charge in a harmonic chart as \(u^+r+u^-s\) and central coordinates as \(u^+\eta+u^-\vartheta\), with \(\det(u^+,u^-)=1\). Analyticity in central coordinates is solved by \(\exp(\eta^{\mathsf T}B(k)\vartheta)\) times an analytic field at \(\eta=0\). In the derivative-symbol convention this gives
\[
 Q_{r,s}=s\cdot\partial_\vartheta+2r^{\mathsf T}B(k)\vartheta,\qquad
 D^{++}=\partial^{++}-\vartheta^{\mathsf T}B(k)\vartheta .
\]
The latter sign comes from the variation \(\eta\mapsto\eta-\vartheta\) in the harmonic raising derivative at fixed central coordinates. The free unit singlet \(b\) is constant in the analytic odd and harmonic variables and solves the slice equation at \(k\): the square of the rank-two \(\vartheta^{\mathsf T}B(k)\vartheta\) is zero. The first charge gives \(2r_1^{\mathsf T}B(k)\vartheta\); the second gives \(2r_1^{\mathsf T}B(k)s_2\) at \(\vartheta=0\). With the signed operators in the [ordinary anchor](six-charge-anchor-20261202.md), the native result is
\[
 8D_2D_1 b=u_2^+u_2^-,
 \qquad t(H)=\begin{pmatrix}0&0\\0&1\end{pmatrix}
\]
on the chosen complex root. Reversing the two charges negates it. Its paired conjugate triplet gives unit norm under the harmonic triplet kinetic, consistent with the independent \(H\) and \(b_7\) kinetic weights.

The [first fermion calculation](p05_omega_first_fermion-20261202.md) supplies \(X/\partial_7=t\) using the unit geometric gauge map \(K_b/K_V=1\). The native auxiliary response is obtained by differentiating
\(-3(\vartheta^2)^2 u_i^-u_j^-t^{ij}/2\) by \(Q_4\) and projecting the cubic term to the \(u^-\) doublet. The complementary harmonics are exactly the ones removable by \(\partial^{++}\Lambda_3\). This determines the degree-three vector prepotential response with neither a fitted \(t(H)\) nor an outgoing fermion rescaling. A common invertible change of the four spinor basis vectors preserves \(b\), its signed descendant, and the resulting charge coefficients.

## Comparison fixed on the untilted vector and scalar

The residual Abelian gauge on the unit vector component fixes \(V_2(a)=-\vartheta^{\mathsf T}B(a)\vartheta\). For this vector and the native scalar \(V_2(\varphi)=i\vartheta^2\varphi\), the degree-one \(Q V_2\) term is canceled by a degree-one, \(u^-\) gauge parameter; its \(D^{++}\) momentum term is retained in the cubic Wess-Zumino response. Four independent active responses on the unit \(a_2=e^2\wedge\omega\) then define the entire map from the four-dimensional on-shell native gaugino space to the ordinary transverse gravitino curvature. Before using the mixed arrow, this map checks all four active responses on the non-collinear \(a_3=e^3\wedge\omega\) and on the adjoint scalar, with native \(\varphi=i\sigma\) on the chosen complex root. This scalar phase has unit modulus and is fixed by the untilted laws. All four radical charges vanish on these free physical columns.

Under that same map the induced auxiliary response gives exactly \(\partial_{p_7}(Q_4H)\) in all 288 transverse curvature rows, including 16 nonzero entries. The coefficients in the gauge-normalized vector bases are
\[
 a_2:\ (-Q_0+iQ_3)/4,\qquad
 a_3:\ (Q_1+iQ_2)/4 .
\]
Reversing the auxiliary term fails. The four unit-vector response columns form a basis on the output space being tested, so any residual convention that preserves these columns, \(b\), and its ordered charge descendants leaves the comparison unchanged. No assertion is made about transformations on the rest of the multiplets, nonlinear terms, or a kinetic matching of the full tilted orbit.

Replay the native stage (no ordinary mixed input) and then the comparison:

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_omega_native_charge_anchor.py
    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_omega_native_charge_anchor.py --compare

[Receipt](p05_omega_native_charge_anchor-20261202.json) SHA-256: 410713d4beb96b7fb15c07400d747133785280af7a70d2c80c214f3d217e16d4.
