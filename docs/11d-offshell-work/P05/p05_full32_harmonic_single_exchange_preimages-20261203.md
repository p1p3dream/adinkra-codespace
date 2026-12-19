# One compact exchange suffices for the harmonic primal preimage bound

**Result.** Fix one compact involution with \(U=U_+\oplus U_-\), each eigenspace of dimension eight. Averaging the squared minimum word-preimage cost over \(v\in S(U_+)\) and \(w\in S(U_-)\), with independent uniform measures, gives a bound of \(24/5\) times the squared norm of any primal top coefficient. The bound is uniform in harmonic grade and in the Hilbert spectator. Thus the full rotation-group Haar average used for real links is unnecessary for the primal part. In combination with the separate dual spanning screen, there is no escaping mixed line in this matched harmonic tower under the single-exchange hypothesis.

## 1. Reduce the exact minimum cost to two occupation numbers

Use the [harmonic preimage operator](p05_full32_harmonic_cycle_charts_top_preimages-20261203.md), not a chosen right inverse. In harmonic grade \(k\), let \(S_{vw}=R_{vw}R_{vw}^*\) for the coefficient map from divergence-free harmonic two-forms to the \(vw\) coefficient. By Hodge star this is the word-preimage cost operator for primal top forms. For \(f\in\mathcal H_k\) the exact squared cost is \(\langle f,S_{vw}^{-1}f\rangle\). The harmonic estimate gives
\[
 S_{vw}\ \ge\ P_{\mathcal H_k}
 \left(I-\frac{N_v+N_w}{k+13}\right)\bigg|_{\mathcal H_k},
 \qquad N_e=X_e\partial_e .
\]
The operator inside the compression on the full Fischer \(\operatorname{Sym}^k U\) is strictly positive. For a positive unit \(F\) and an orthogonal projection \(P_H\), the inverse on \(H\) of \(P_H F|_H\) is bounded above by \(P_H F^{-1}|_H\): in the variational formula for \(\langle x,F^{-1}x\rangle\), restricting the test vector to \(H\) computes the compressed inverse. Therefore it suffices to bound the average of the following full symmetric-tensor operator:
\[
 \frac{k+13}{k+13-N_v-N_w}.
\]

In the orthogonal sector \(\operatorname{Sym}^r U_+\otimes\operatorname{Sym}^s U_-\), \(r+s=k\), the two number operators commute and \(N_v\le r,\ N_w\le s\). If \(r\ge s\), there is the pointwise operator bound
\[
 \frac{k+13}{k+13-N_v-N_w}
 \ \le\ 2\,\frac{r+13}{r+13-N_v}.
\]
For \(s>r\) use the symmetric bound with \(w\). The sector decomposition is unchanged as \(v,w\) vary within the fixed eigenspaces. It need not be respected by the harmonic projection to use the full-space upper bound.

## 2. Uniform axis average on the sphere

For an \(m\)-dimensional real space and a random unit vector \(v\), \(N_v\) has eigenvalues \(0,\ldots,r\) on \(\operatorname{Sym}^r\); it counts occupations of that axis in the orthonormal Fischer model. For any \(c\ge1\), the exact finite Newton expansion on an occupation eigenvalue \(t\) is
\[
 \frac{r+c}{r+c-t}=
 \sum_{j=0}^{t}\frac{(t)_{\underline{j}}}{(r+c-1)_{\underline{j}}}.
\]
For example, integrate \((r+c)x^{r+c-t-1}\) from zero to one, expand \(x^{-t}=(1+(1-x)/x)^t\), and evaluate each beta integral. The coefficients are nonnegative and \((r+c-1)_{\underline{j}}\ge(r)_{\underline{j}}\) for \(j\le r\).

On \(\operatorname{Sym}^r\), the normalized factorial moment \((N_v)_{\underline{j}}/(r)_{\underline{j}}\) is the compression of \(P_v^{\otimes j}\otimes I^{\otimes(r-j)}\) from the full tensor product, where \(P_v\) is orthogonal projection to the axis. This is the probability of finding the first \(j\) factors on the axis in a symmetric occupation state. The average of \(P_v^{\otimes j}\) is the frame operator of the unit vectors \(v^{\otimes j}\). Its norm is at most
\[
 m_j=\int_{S^{m-1}}|\langle v_0,w\rangle|^j\,dw,
\]
because the corresponding Gram operator has kernel \(\langle v,w\rangle^j\) and its absolute row and column integrals equal \(m_j\). Thus the averaged axis resolvent is at most \(\sum_{j\ge0}m_j\) times the identity, uniformly in \(r\) and \(c\ge1\).

For \(m=8\), write \(z=\langle v_0,w\rangle\) for uniform \(w\in S^7\). Then
\[
 \sum_{j\ge0}m_j=\mathbb E\frac{1}{1-|z|}
 \ \le\ 2\mathbb E\frac{1}{1-z^2}=\frac{12}{5}.
\]
The last equality follows directly from the one-coordinate density proportional to \((1-z^2)^{5/2}\) on \([-1,1]\). Combining sectors gives the \(24/5\) bound for the two-axis resolvent. Compressing back to harmonics preserves it. The same operator bound holds after tensoring with the identity on any Hilbert multiplicity. No transitivity of physical Spin(9) on orthonormal pairs, or covariance under the full product of the two rotation groups, is assumed for the kinetic.

## 3. Implication for the matched harmonic tower

A physical line in the primal socle consists sitewise of top coefficients. For any square-summable sequence of these coefficients, Tonelli applied to the nonnegative minimum costs gives finite total squared cost for almost every one of the **available** pairs in \(S(U_+)\times S(U_-)\). The minimum-norm preimages therefore form an actual Hilbert-summable preimage for that pair. Finite early components, if compatible with the corresponding word closure, add only finite cost.

An oppositely matched analytic simple crossing under this one compact involution needs the physical line to lie in the closure but outside the actual image for **every** such pair: the involution fixes \(v\), reverses \(w\), and exchanges the two eigenlattices of the normalized pair word. The average proves this requirement cannot hold for a primal top profile. The independent dual spanning screen removes the dual-head part of a mixed line by the same available pairs, leaving the primal argument above. The conclusion concerns this actual harmonic syzygy/cosyzygy tower, its Hilbert norms and the matched simple-crossing contract, not arbitrary infinite charge modules or observable-only pairings. There is no new kinetic fit or replay of the analytic charts in this calculation.
