# External angular continuation for the independent-axis N[3,2] read

This is one bounded continuation of the factored rank-one prefix, not a direct two-frame expansion. The separately attached-axis arm was not run.

For compact first and second longitudinal vectors, let \(g_A(n)\) and \(g_B(m)\) be the rotations through the two angles, now with independent unit transverse axes. Writing \(x,y\) for the cosines and \(c=n\cdot m\), the longitudinal block of \(g_B(m)g_A(n)\) is
\[
 U=\begin{pmatrix}x&0\\-c\sin\theta_1\sin\theta_2&y\end{pmatrix}.
\]
The sign follows from rotating the first longitudinal vector to \(x e_0+\sin\theta_1\,n\), then taking its second longitudinal component after \(g_B\). Thus \(p=1+\det U\) is unchanged, and \(q-p^2\) is the orthogonal-frame value times \(1-c^2\). The long-axis stabilizer and transverse compact averaging act here on the whole residual and the averaged adjoint probe. In particular the \(h=0\) restriction is exactly the previously bound single-plane line, not a new sampled overlap.

Write \(f=E_1(p)+zE_2(p)+z^2 k\) with \(z=q-p^2\). The independent-axis integral rescales \(z^j\) by \(\alpha_j=\mathbb E(1-c^2)^j\). At \([t^6h^4]\) only \(j\le2\) contribute, with \(\alpha_1=8/9\) and \(\alpha_2=80/99\), using the second and fourth moments of a coordinate on \(S^8\). The normalized known contributions are \(E_1[3,2]=10M_2\) and \((zE_2)[3,2]=-48M'_1\), with \(M'_1=(5M_2-N[2,1])/16\). Subtract the independently averaged known contributions, divide the remainder by \(\alpha_2\), and restore the orthogonal-frame known contributions. In the sealed normalization the resulting conversion is
\[
 N_{\rm orth}[3,2]=30218+49961\,N_{\rm ind}[3,2]\pmod{65521}.
\]
It uses only the completed lower sectors; no one-attached-arm coefficient enters.

The implementation applies the rank-one Casimir polynomials from the earlier preflight in the adjoint order. Each step uses small signed-orbit spills, external sorted modular merge, and a disk quota. It prunes a monomial only when its minimal half-switch distance to the literal final \(D^*\) support exceeds the number of slot moves remaining. This distance is the number of radical lambda/spectator slots plus the absolute deviation of the theta radical count from six. In each relative Casimir move at most two slots change halves. Weighted polynomial sums retain all surviving combinations; no diagonal conditions are imposed monomial by monomial.

A rational vector-plane check at \(x=3/5,y=5/13,c=3/5\) gives \(U_{10}=-144/325\) and verifies the stated transfer. The one-plane identity and the known \(z^0,z^1\) contributions are preserved with their stated factors.

The second-heading powers completed at 1,224 and 123,058 terms, matching the bounded prefix. The first-heading first power completed with 7,607,877 merged terms. The next power hit the 6 GiB total-disk guard: 6,575,323 of those input terms had been visited, with 1,435,531,320 viable elementary pair words and 3,535 run files holding 6,348,698,088 bytes. The folded chunk peak was 150,314 terms; the process max RSS was 132,202,496 bytes, with 254.64 seconds elapsed. No cofactor request was formed. Neither the memory cap nor the pair-operation cap was the limiting stage.

A bounded continuation can reuse the completed first power, but must merge angular output **online** as runs are produced, rather than retain all unmerged runs until the end of the second power. A size-tiered external merge can cancel repeated keys before the disk guard, with pass-specific input checkpoints so the final unflushed chunk is not mistaken for a committed prefix. The current partial second-power runs are not a completed checkpoint; the last reported input count includes the uncommitted tail. No continuation, cap increase, or other coefficient was started. The full switch-rule partial remains \(14564\bmod65521\).

[Receipt](p05_full32_nonminimal_metric_n32_ind-20261203.json). Checker: p05_full32_nonminimal_metric_n32_ind.py and its external angular-step kernel.
