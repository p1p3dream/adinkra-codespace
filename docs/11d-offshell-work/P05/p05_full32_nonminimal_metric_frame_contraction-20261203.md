# First bounded angular contractions of the full metric residual

**Result.** Two scalar contractions of the full residual were evaluated, for unprojected angular powers zero and one. This is a factored contraction benchmark, not a Casimir projector application, a complete Gram column, or a lift.

## Factored read of the source

Fix the literal test \(\ell\) at \(\lambda=e_{16}+i e_{18}\), spectator \(e_{16}\), and word \((1,2,3,4,7,14,31)\). Let \(b=D^*\ell\), using the positive Fischer metric; write \(s=D^*r\) for the adjoint of the **whole** diagonal-subtracted residual. The compact/boost group \(H\) fixes \(s\). Thus in a moment one may replace \(\ell\) and \(b\) by their \(H\)-averages without changing the value. In particular for \(\mathcal C=C_{11}-C_9\) the bounded contraction is
\[
 \langle b,\mathcal C^j s\rangle
   =\left\langle H_4 Tq_0\mathcal C^j b,\,\widetilde r\right\rangle,\quad j=0,1.
\]
In the second expression the \(H_4\) harmonic lift makes the pairing independent of the polynomial representative \(\widetilde r\). No raw noninvariant point evaluation is used as the finite-angle spherical bra.

The implementation acts on the short bra, contracts \(q_0\), keeps only literal top coefficients, and inserts the harmonic degree-four correction **before** feeding sparse covector requests into the alternating finite \(\Phi_0\) circuit. It combines the source \(-\Theta F\) and the term \(q_0(K\partial_{\lambda,v}F)/4\) at the request level. For powers zero and one, the restrictions (raw top terms, harmonic terms, distinct circuit requests after cancellations) are \((13,13,25)\) and \((912,1556,3190)\). Thus no angular power is expanded on the full residual polynomial. The first action is evaluated with the explicit Clifford derivations, without raising the earlier sparse cap.

Modulo \(65521\), the two whole-residual contractions in the common six-derivative numerator scale, including the archived metric factor \(-1/16\), are \(3000,25527\). The zeroth value is independently \(5\cdot600\): the adjoint anticommutator has Euler degree five, and its possible \(h_{\rm act}q\) correction has active theta in the span of labels 16 and 18, which do not occur as the active label in this word.

For the absolute normalization in the finite comparison, the differentiated \(D_0\) factors are \(Q_{BF}^{\mathsf T},-J_9/54,-Q_{BF},-\mathrm{weighted}\,HB/216,-H_2/2160,-H_3/23760\). The factor \(1/2\) in the quadratic charge polynomial cancels in its theta-directional derivative. The five block signs cancel the separate-factor sign \((-1)^{0+1+\cdots+5}\), and the six \(-h\) signs multiply to \(+1\). The six Euler denominators are \(1,3,4,6,8,10\). The resulting common denominator is \(3448023220224000\); its inverse is a unit at the stated prime. With this denominator the metric-normalized moments are \(31290,42820\). This is the polynomial comparison normalization, not the regulated action normalization.

## Invariant two-angle control

For a known allowed ket, use the covariant column \(B(u)=K\partial_{\lambda,v}\widetilde\Phi_0(u)\), with \(u=4\eta_\perp\) in the raw transverse scale, and use \(B(\eta)\) for the scalar control. Rotate the compact longitudinal plane into two disjoint transverse planes by angles \(\theta_1,\theta_2\) after the time direction is Wick rotated. For \(z=\sin^2\theta_1+\sin^2\theta_2\), the actual \(H\)-average of the rotated **metric input** is
\[
 \Pi_H(g\cdot u)=2z\,\eta+\left(1-\frac{11z}{18}\right)u .
\]
Indeed the averaged longitudinal diagonal is \(2z\) and the transverse diagonal is \(4-4z/9\). Equivariance of \(B\) lets this average be taken in the small metric input, rather than averaging spin monomials. Evaluating with the \(H\)-averaged bra then gives the two-angle radial coefficient. At \(z=1\) its raw residue is \(5842\). Differentiating at the base gives \(22\langle b,B(u)\rangle-72\langle b,B(\eta)\rangle\) for the transverse control and zero for the scalar. These agree with the explicit low-power Clifford contractions: the seed reads are \((4481,48138)\) and their first angular reads are \((0,15673)\), in the same raw scale. The bra averaging is justified by the equivariant small metric projection; it is not a claim about an unaveraged evaluation at nonzero angle.

The remaining computation is the allowed-projector contraction on the **full** \(D^*r\), followed by the source relation or a dual test. Higher angular moments and the first projected \(Gr\) were not computed. No diagonal directions were removed one column at a time.

[Deterministic receipt](p05_full32_nonminimal_metric_frame_contraction-20261203.json). Checker: p05_full32_nonminimal_metric_frame_contraction.py.
