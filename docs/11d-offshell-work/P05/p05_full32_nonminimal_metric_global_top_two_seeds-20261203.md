# Two independent global theta-eight top columns

Use the [Lorentz-scalar seed construction](p05_full32_nonminimal_metric_global_top_seed-20261203.md) twice, with \(F=\widetilde\Phi_0(\eta)\) and with \(F=\widetilde\Phi_0(u)\), where \(u\) is the archived raw transverse metric Euler tensor (diagonal 4 in directions 2 through 10). The map \(F\mapsto K\partial_{\lambda,v}F\) is Lorentz-equivariant before quotienting. The second column has only scalar and symmetric-traceless isotypes, and is compact invariant and boost zero at the fixed \(u\); thus both columns belong to the genuine joint-cubic domain, not a recovered slice kernel. Both use \(A_6=Y_5=0\).

At the same cone point \(a=e_{16}+i e_{18}\) and top word \((1,2,3,4,7,14,31)\), take the spectator reads \(v=a\) and \(v=e_{16}\). The first uses the frozen-spectator homogeneity identity. For the second use the actual \(q_0\)-contraction of the two inserted active theta labels into \(K\,\partial_{\lambda,e_{16}} F\). Exactly two \(C\)-pairs contribute per insertion. Differentiate the actual four linear-in-lambda cofactor factors by the product rule, retaining all four contributions in the alternating six-derivative circuit. The [receipt](p05_full32_nonminimal_metric_global_top_two_seeds-20261203.json) lists the four contributing exterior terms and signed multipliers. In the archived common numerator scale the literal minor modulo \(65521\), with \(i=24297\), is
\[
 \begin{pmatrix}16689&23181\\4481&48138\end{pmatrix},
 \qquad \det=64346.
\]
This proves characteristic-zero rank at least two in the global \(B_8\) top image. All evaluations are on the actual cone and the determinant is from integer Gaussian numerators. This is neither full coverage nor a test that the prescribed source lies in the span.

## Exact quadratic Casimir separates the adjoint projector

One central operator suffices for the proposed target-side construction after restricting to compact invariants and boost zero. Every highest weight that can contribute to a compact scalar is \((a,b,0,0,0)\). In the full \(\lambda^3\theta^8\)-spectator degree there are twelve spinor slots, so \(0\le b\le a\le6\); quotienting the Lorentz-stable ideal cannot add types. In long-root length-two normalization the quadratic Casimir eigenvalue is \(a(a+9)+b(b+7)\). The allowed shapes give \(0,18,22,40\), none shared by any forbidden shape in this box. The receipt lists all 27 distinct safe nodes, without assuming any candidate occurs. Lagrange interpolation equal to one on the four allowed nodes and zero on the other nodes is therefore an exact projector on this compact/boost sector of the genuine quotient. In a positive compact-form normalization it is the orthogonal projector. No claim is made about separation before the compact and boost restriction. All node differences are units modulo \(65521\).

This explicit filter removes the spectral-separation question for the adjoint route. Applying it to a spanning set of actual \(D^*\) functionals, computing the resulting top Gram and finding a whole-source preimage or a full dual remain open.

Checker: p05_full32_nonminimal_metric_global_top_two_seeds.py.
