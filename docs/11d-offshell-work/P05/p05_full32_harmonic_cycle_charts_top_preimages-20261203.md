# Harmonic syzygies: uniform analytic charts and the top-profile preimage bound

**Result.** The PBW/Fischer norms on the growing primal harmonic cycles admit uniform bounded analytic charts and their actual opposite duals. The normalized canonical top singlet in the typed amplification by \(\mathcal H_k^\vee\) has squared minimum pair-preimage cost at most \(13/6\), uniformly in grade and pair. Thus the canonical singlet does **not** use the nonclosed word range. In a real matched link, averaging over all real pairs excludes every square-summable **primal top** profile, with arbitrary spectator multiplicity. These conclusions do not assess arbitrary dual or mixed profiles, and they do not construct a kinetic.

## 1. Harmonic cycle charts and exactness

Let the word space in PBW coordinates be \(\Lambda^\bullet U\), \(n=\dim U=16\), and let \(\mathcal H_k\) be harmonic homogeneous polynomials of degree \(k\) on \(U\), with Fischer norm. Wedge and contraction are Hilbert adjoints, as are \(X_i\) and \(\partial_i\). Put
\[
 a=\sum_i\varepsilon_i\partial_i,\qquad b=\sum_i\iota_i\partial_i,\qquad P=(-1)^p
\]
where \(p\) is PBW word count. Right Clifford multiplication is \(R(q_i)=(\varepsilon_i-\delta\iota_i)P\), so the right differential is \(D_+=(a-\delta b)P\) on the positive order. \(D_+^2=\delta\Delta\) and hence zero on harmonics. The normalized differential \(d_+=a-\delta b\) differs only by the invertible parity and has the same image and cycles. On the negative order use \(d_-=a+\delta b\).

On harmonic \((p,k)\) the adjoint of \(a\) is the harmonic projection of \(\iota_X=\sum_i X_i\iota_i\). For a harmonic coefficient \(f\) of degree \(k\), the projection of \(X_i f\) is \(X_i f-|X|^2\partial_i f/(2k+n-2)\). The exact compressed Hodge Laplacian is therefore
\[
 L_a=aa^*+a^*a=(p+k)I-\frac{2}{2k+n-2}\,b^*b .
\]
Indeed, in the unrestricted space the anticommutator with \(\iota_X\) is \(p+k\); differentiating the projection correction adds \(2\varepsilon_X b\), while the other corrections have a factor \(|X|^2\) and are killed by harmonic projection. The unrestricted anticommutator \(\{b,\varepsilon_X\}=k+n-p\) gives \(b^*b\le(k+n-p)I\) also on harmonics. Since \(b=0\) on \(p=0\), these formulas give \(L_a\ge k/2\) for \(k\ge2\). At \(k=0\) the only kernel is the scalar at \(p=0\); at \(k=1\) it is the trace vector \(\theta=\sum_i e_i X_i\) at \(p=1\). At that bidegree \(b\) lands in the scalar line and \(b^*1=\theta\), \(b\theta=n\), so the rest of that block is nonsingular. All low positive eigenvalues are at least one.

Write \(s=a^*L_a^+\) and let \(\pi\) be projection onto these two harmonic homology lines. Then \(as+sa=1-\pi\) and \(\|s\|_{\mathcal H_k}\le\sqrt{2/k}\) for \(k\ge2\), with the low bounds just stated. The operator \(s b\), preserving \(k\) and lowering \(p\) by two, has norm at most \(5\) uniformly: use \(\sqrt{k+n-p}\) to bound \(b\), followed by the estimate at \(k-1\). It has ninth power zero. Thus
\[
 U_\pm=I\mp\delta\,s b
\]
are polynomial units, with polynomial inverses of degree at most eight and bounds uniform in \(k\) on any fixed bounded \(\delta\)-disk. From \(ab+ba=0\) on harmonics,
\[
 aU_{\pm,k}=U_{\pm,k-1}d_{\pm,k}\ \pm\ \delta\,\pi_{k-1}b .
\]
The correction vanishes for \(k\ge2\). In particular the \(k=2\) trace projection vanishes since \(b^*\theta=0\) (wedge by \(X\) on \(\theta\) is zero). This proves that \(U_{\pm,k}^{-1}\) identifies the intrinsic null cycle norm with the integral analytic cycles at every \(k\ge2\). It also proves exactness in all these positive stages, since the central complex is acyclic there.

At \(k=1\), \(U_{\pm,1}\) fixes \(\theta\), because \(s\) kills the lowest scalar. The trace vector maps to \(\mp n\delta\), while \(\operatorname{im}a_2\), transported by \(U_{\pm,1}^{-1}\), is the image of \(d_{\pm,2}\) and is killed by the next differential. Since \(\ker a_1=\operatorname{im}a_2\oplus\mathbb C\theta\), the integral cycle chart uses \(\operatorname{im}a_2\), **not** the larger pointwise null kernel. This proves exactness at that stage too. At degree zero the right coefficients \(q_i\) generate the actual augmentation ideal, with quotient \(S\), as in the [first finite maps](p05_full32_syzygy_opposite_pair_homology-20261203.md). No norm for the finite weighted augmentation ideal has to be obtained by restricting the ambient norm to a special-fibre injection that loses rank.

## 2. Actual opposite and bounded Hilbert charts

In grade \(k\), \(g_k=(-i)^{p+k}\) is unitary in PBW/Fischer coordinates and \(g_k^2=(-1)^{p+k}\), the graded field parity. It relates the two actual charges by \(g^{-1}q_-g=i q_+\). In right differential coordinates it gives \(D_{-,k}g_k=g_{k-1}D_{+,k}\); for the normalized differential \(a\) has the same sign and \(b\) the opposite sign between the two transported grades. Since \(s=a^*L_a^+\), the unitary also transports the homotopy, and \(U_{-,k}g_k=g_k U_{+,k}\). All these are bounded uniformly on the Hilbert sum; left unit charges on the ambient modules are bounded by \(1+|\delta|\), so their chart-conjugates on the cycles are uniformly bounded and analytic. Use the actual continuous linear dual of the negative cycle chart for dual sites. Restricting the ambient top pairing to a cycle subspace need not be perfect and is not the prescription here. Each tensor amplification by a Hilbert spectator with identity charge action preserves the chart bounds.

Thus the PBW/Fischer cycle norms and the actual opposite transport can be put on common norm-analytic Hilbert domains. This does not yield the stated simple crossing: bounded charges and possible nonclosed word images are weaker than a matched Fredholm kinetic with the required kernel.

## 3. Exact minimum-preimage test on primal top coefficients

At \(\delta=0\), \(W=q_vq_w\) acts by exterior wedge by \(v\wedge w\) up to an overall sign, for fixed orthonormal real \(v,w\). For a desired top coefficient \(f\in\mathcal H_k\), only PBW degree \(n-2\) can contribute to the preimage of the top degree, by the orthogonal degree decomposition. Under Hodge star its central cycle condition is \(b\alpha=0\) on harmonic two-forms, and the output is the coefficient \(\alpha_{vw}=f\). At \(k=1\) this degree is far from the trace exception, so the same cycle condition is the integral specialization. Define \(R_{vw}\) to be this coefficient map restricted to \(\ker b\), and \(S_{vw}=R_{vw}R_{vw}^*\). The squared minimum preimage norm is \(\langle f,S_{vw}^{-1}f\rangle\) whenever \(S_{vw}\) is positive definite.

The \(b\)-Hodge Laplacian, by Hodge star, is
\[
 L_b=(k+n-p)I-\frac{2}{2k+n-2}a^*a .
\]
On the target \((p,k')=(1,k-1)\) of \(b\) from harmonic \((2,k)\), it is at least \(k+13\) for \(k\ge1\), using \(a^*a\le p+k'\). Projecting \(v\wedge w\otimes f\) off \(\ker b\) therefore costs at most
\[
 \frac{\|\partial_v f\|^2+\|\partial_w f\|^2}{k+13}.
\]
This follows from the Hodge pseudoinverse on \(\operatorname{im}b\), on which \(L_b=bb^*\). In particular, if \(N_\parallel=X_v\partial_v+X_w\partial_w\),
\[
 S_{vw}\ \ge\ I-\frac{\operatorname{Proj}_{\mathcal H_k}N_\parallel}{k+13}>0 .
\]
For \(k=0\) the preimage problem is just the exterior coefficient map and has cost one.

Separate the two-plane of \(v,w\) and its fourteen-dimensional orthogonal complement. In transverse harmonic type \(j\) the plane degree is at most \(k-j\); a coefficient polynomial in the plane variables of degree \(k-j\) extends uniquely by successive even powers of the transverse radius using the harmonic recursion. Indeed \(\Delta_\perp(r_\perp^{2s} H_j)=2s(2j+14+2s-2)r_\perp^{2s-2}H_j\), so the coefficients of higher powers are determined by repeated plane Laplacians of the initial coefficient. Hence the dimension of that type is \((k-j+1)D_j^{14}\), with \(D_j^{14}=\dim\mathcal H_j(\mathbb R^{14})\). The operator \(S_{vw}\) preserves these orthogonal transverse types by rotation covariance. Its inverse is at most \((k+13)/(j+13)\) on type \(j\). Using \(D_j^{14}/(j+13)\le\binom{j+11}{11}/6\), one obtains
\[
 \frac{\operatorname{Tr}(S_{vw}^{-1})}{\dim\mathcal H_k(\mathbb R^{16})}
 \le
 \frac{(k+13)\binom{k+13}{13}}{6\,\dim\mathcal H_k(\mathbb R^{16})}
 =\frac{14(k+13)}{6(2k+14)}
 \le \frac{13}{6}.
\]
The normalized identity coefficient in \(\mathcal H_k\otimes\mathcal H_k^\vee\), tensored with the PBW volume, realizes this normalized trace as its exact minimum cost. Consequently every square-summable profile of these canonical singlets has a square-summable sequence of exact preimages, for **every** pair. This excludes this natural typed amplification irrespective of the smaller word singular values on other exterior degrees.

For a physical real link the conclusion holds more generally. Averaging \(S_{vw}^{-1}\) over all real orthonormal pairs gives a scalar operator on \(\mathcal H_k\), since the operators are rotation-covariant and the harmonic space is irreducible under the full rotation group. Equivalently, a commuting operator takes the zonal evaluation vector at each point to a multiple of itself (the stabilizer-fixed zonal line is one-dimensional), and transitivity and spanning by evaluations make the multiple constant. Its scalar is the normalized trace above. This tensorizes with any Hilbert multiplicity. Therefore for an arbitrary square-summable profile of primal top coefficients the averaged sum of squared minimum costs is bounded by \(13/6\) times its norm squared. Nonnegativity and Tonelli imply finite total cost for almost every fixed real pair. Such a profile cannot satisfy the required nonmembership in the actual word image at **every** pair. This last averaging argument does not apply to a single compact involution supplying only its own selected pairs; the canonical identity obstruction already holds pairwise. No conclusion here concerns a genuinely mixed primal/dual coefficient, dual head amplifications, or a change of source/kinetic contract.
