# Fixed theta-nine promotion to the actual momentum quotient

At the sealed pair \(a=e_{16}+i e_{18}, v=e_{20}\), the six-radical theta-nine defect of the unchanged 15-term \(C_{10}\) vanishes modulo the actual momentum line, not just after deleting both active momentum labels. This gives a signed restriction on \(B_8\). One literal row of that restriction is independent of the theta-seven chart and jointly solvable with its 42 rows. No full \(B_8\) lift is certified.

## Exact promotion

Use \(k=(e_0-e_1)/2\) in the literal source convention and write \(P_6\) for projection onto exactly six radical theta labels \(0,\ldots,15\) after evaluating the sealed spinor and spectator. The archived Clifford rows give
\[
q_0=\iota_a,\qquad M_k=-m\wedge,\qquad
m=\theta^{16}+i\theta^{18},\qquad n=\theta^{16},\qquad
\Theta(v)=v^TC\theta=\theta^5.
\]
In particular \(\iota_a m=\iota_a\Theta=0\) and \(\iota_a n=1\). The projection commutes with \(\iota_a\) and with \(m\wedge\), which only touch active labels.

The prescribed source on this sector is \(P_6Y_9=-P_6(\Theta y_8)\). Here \(x=\Phi(k;\ell^2)\) and \(y=d_kx=\Phi(k;E_{\rm met}(k)\ell^2)\); \(y_6\) and \(y_8\) are the zeroth and first momentum coefficients of the finite comparison on the pinned metric Euler input. The [source prescription](p05_full32_metric_theta_nine_source_row-20261203.md) supplies the minus sign. The [full first-momentum routing](p05_full32_metric_theta_nine_block-20261203.md) binds the six paths of \(\Phi_1\) with the half slash, and the [finite Koszul comparison](../../adynkra-11d-finite-koszul-comparison-20260913.md) gives \(d_k\Phi=\Phi d_{\rm component}\). Therefore \(d_ky=d_k^2x=0\); its theta-seven identity is \(q_0y_8=-M_ky_6=m\wedge y_6\). The two nonzero archived coefficient cancellations \(\pm326/225\) and \(\pm326i/225\) bind these signs; the full identity follows from the chain map, not from those controls.

For the unchanged \(C_{10}=\Theta(v)D_9\), set
\[
E=P_6(\iota_a C_{10}+\Theta y_8).
\]
Both summands have the factor \(\Theta\) at this evaluation: \(\iota_a C_{10}=-\Theta\,\iota_a D_9\). In the chosen signs,
\[
\iota_a E=-P_6(\Theta\,\iota_a y_8)=m\wedge P_6(\Theta y_6).
\]
The first equality uses \(\iota_a^2=0\), not a new source read. The [complete fixed-pair projection](p05_full32_metric_d9_hook_stream_complete-20261203.md) proves \(E=0\bmod(m,n)\) because the span of \(m,n\) equals that of \(\theta^{16},\theta^{18}\). Only the quotient by \(m\) is used as a chain quotient. In that quotient, write \(E=n\wedge U+V\) with \(U,V\) using neither momentum label. Reduction modulo \(n\) gives \(V=0\), and contraction by \(a\) gives \(U=0\), since contraction kills all complement generators. This proves \(E=0\bmod(m)\) exactly on the specified sector.

## Signed restriction and a genuine independent row

Set \(\iota_\eta=-i\iota_{18}\) and \(F=\iota_\eta E\). The identities \(\iota_\eta m=1\) and \(m\wedge E=0\) give \(E=m\wedge F\). Thus the full theta-nine defect is \(m\wedge(F-P_6B_8)\); it vanishes exactly if
\[
[P_6 B_8]_m=[F]_m.
\]
The class on the right does not depend on the choice of quotient representative. It satisfies \(\iota_a[F]_m=-[P_6(\Theta y_6)]_m\). The top equation \(P_6(M_k A_6+\iota_a B_8)=-P_6(\Theta y_6)\) gives the same contraction, but leaves the \(\iota_a\)-closed component undetermined. In particular one cannot fix a preferred \(B_8\) section of the top map and test only that section.

Let \(K=\theta^TC\theta/2\), \(R_i=\lambda^TC\Gamma_i\theta\), and \(S_{ij}=\lambda^TC\Gamma_{ij}\theta\). With both indices of \(S^{ij}\) raised using the Cartan Minkowski metric, define the Lorentz scalar
\[
D_9^{(0)}=K^3\wedge\sum_{i<j}R_i\wedge R_j\wedge S^{ij},\qquad
B_8^{\rm ker}=q_0\,\partial_{\lambda,v}D_9^{(0)}.
\]
The directional derivative is taken on the displayed upstairs polynomial, before cone reduction. The result is linear in \(v\), lambda degree three and theta degree eight; its covariance follows from the full contracted scalar and the equivariance of directional differentiation and \(q_0\). It is a genuine scalar column in the allowed \(B_8\) space. Globally \(q_0 B_8^{\rm ker}=0\), so adding it preserves the entire theta-seven polynomial with \(A_6\) unchanged.

Use the ordered quotient word \(\beta=(0,1,2,4,6,7;17,19)\). This word avoids \(\theta^5,\theta^{16},\theta^{18}\); since \(F\) is divisible by \(\theta^5\), its required quotient coefficient is zero. The literal Clifford and exterior calculation gives
\[
[P_6B_8^{\rm ker}]_m[\beta]=-18,\quad
(M_kP_6B_8^{\rm ker})[\beta\cup16]=18,\quad
(M_kP_6B_8^{\rm ker})[\beta\cup18]=-18i.
\]
To compute it, the checker first differentiates the cubic in \(R,R,S\) by the product rule. \(K\) has one radical and one active slot in each term, with \(\iota_a K\) purely radical. Hence the only six-radical contribution comes from \(3K^2(\iota_a K)\) times the purely radical part of the differentiated cubic. That part has 44 terms. Direct contraction of the full evaluated polynomial agrees on all 5,016 nonzero six-radical coefficients. The checker takes the actual quotient by substituting \(\theta^{18}=i\theta^{16}\), not by deleting both labels.

Thus the homogeneous condition \([P_6 B_8]_m[\beta]=0\) is not automatic even on the full genuine top fibre. From any genuine top solution one may add \(tB_8^{\rm ker}\) with \(t=[P_6 B_8]_m[\beta]/18\) to set exactly this row, leaving the rest of the top kernel subject only to the new row. In the quotient normalization the [sealed top square](p05_full32_metric_b8_curvature_pilot-20261203.md) extends to a 43-row unit minor \(8949(-18)=35481\bmod65521\); for the actual inserted-16 theta-nine row the residue is \(30040\). This uses no new read of a top column or the source. The other rows of the quotient condition, higher theta degrees and other \((a,v)\) remain open.

[Receipt](p05_full32_metric_d9_momentum_promotion-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_d9_momentum_promotion.py).
