# A genuine global scalar primitive has nonzero closed top

**Result.** The scalar part of \(B_8\) has a nonzero literal top image in the coupled metric closure test. This is a global polynomial primal column, not a rank of the 42-dimensional target comparison or a match to the metric source.

Let \(F=\widetilde\Phi_0(\eta)\) be the Lorentz trace antifield representative **before** quotienting by the eleven quadrics, using the finite zero-momentum Koszul circuit. The tilde matters: the following derivative is taken upstairs, not asserted to descend as an operation on the quotient. With the archived antisymmetric invariant spinor form \(C\), use
\[
 K={\tfrac12}\theta^{\mathsf T} C\theta,\qquad
 B_8(v)=K\,\partial_{\lambda,v}F .
\]
Here the spectator labels the spinor input \(v\) of the cochain; using \(C\) identifies this convention with the dual-coordinate spectator. The map is Lorentz-equivariant: the trace, the finite representative and \(K\) are invariant, and the constant directional derivative is equivariant as a map with spinor input. Reducing its result gives a genuine scalar in the global \(\lambda^3\theta^8\) domain. In particular all joint cubics hold, before taking the top, and this construction sets \(A_6=Y_5=0\).

For the selected literal evaluation use \(a=e_{16}+i e_{18}\), put \(\lambda=a\), and evaluate the spectator on \(v=a\). At this evaluation the Euler identity on the homogeneous lambda degree four gives \(\partial_{\lambda,v}F=4F\). One must freeze the spectator when acting by \(q_0\). The upstairs commutator is
\[
 q_0\partial_{\lambda,v}F=\partial_{\lambda,v}(q_0 F)-\iota_v F .
\]
At \(\lambda=v=a\) the first term is \(5(q_0F)(a)\), by homogeneity, and the second term equals \((q_0F)(a)\). Both vanish because the trace representative is closed modulo the genuine ideal and \(a\) is on the cone. Consequently \((q_0 B_8)(a,a)=4(q_0 K)(a)F(a)\), and the archived frame gives \((q_0 K)(a)=\theta^1+i\theta^3\).

The top word \((1,2,3,4,7,14,31)\) has six radical theta labels and one active theta label. Both contributing exterior signs are positive. The new exact cofactor for the trace word \((2,3,4,7,14,31)\) is \(1494143395430400\,i\); the independent saved cofactor for \((1,2,4,7,14,31)\) is \(1264275180748800\). In the same nonzero common numerator scale this yields
\[
 [Tq_0 B_8](a,a)_{(1,2,3,4,7,14,31)}
 =11033674304716800\,i\ne 0.
\]
The checker binds the archived frame and the old cofactor without replaying that row; only the new cofactor is evaluated. Because this value is on the actual cone, it cannot arise from an ideal representative. This proves a nonzero literal scalar image, not that the whole \(Tq_0\) image contains the pinned metric top. The other global isotypes and possible coupled \(A_6\) columns remain in the test.

[Exact receipt](p05_full32_nonminimal_metric_global_top_seed-20261203.json). Checker: p05_full32_nonminimal_metric_global_top_seed.py.
