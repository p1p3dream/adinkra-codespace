# A single null-Hessian kernel direction cannot carry a Rarita survivor

19 November 2026. For the canonically gradient-compensated corrected 77-column line, the first uncurled metric equation and the ordinary Rarita Euler equation force the literal gravitino to be an actual gradient on every full-catalecticant cubic origin base whose Hessian has generic corank at most one on the null quadric. This requires neither invertibility on the quadric nor a Perazzo split. Any remaining exceptional cubic with Rarita curvature must have **generic Hessian corank at least two on the null quadric**.

## From the actual quadratic metric equation to a primitive syzygy

On the cubic Gorenstein base \(p_i p_j=\sum_k c_{kij}v_k\), \(p_i v_j=\delta_{ij}u\), the coefficientwise quadratic metric equation is
\[
 C(x)Y(x)=\Gamma(x)\psi(x),\qquad C(x)_{ij}=\sum_k c_{ijk}x_k,\qquad \Gamma(x)^2=q(x)I,
\]
with independent formal variables \(x\) and linear spinor-valued tuples \(Y,\psi\). It is an identity in the free polynomial ring. Write \(A=\mathbb Q(i)[x]/(q(x))\) and \(Z=\Gamma(x)Y(x)\bmod q(x)\). Then \(C Z=0\) and \(\Gamma Z=0\) on \(A\).

The affine quadric ring \(A\) is factorial. In a Witt pair, \(q=uv+q'(y)\) with \(q'\) nondegenerate of rank nine. The element \(u\) is prime because \(q'\) is irreducible, and \(A[u^{-1}]\) is a Laurent polynomial ring. For a direct proof, an irreducible not associated to \(u\) remains irreducible after localization: remove all factors of \(u\) from the two numerators of a proposed factorization and compare the \(u\)-valuations. It is therefore prime in the localization, and the same valuation argument contracts its divisibility back to \(A\). The ring is Noetherian, hence atomic, so all its irreducibles are prime.

If \(C\) is invertible over the fraction field of \(A\), then \(Z=0\), giving the earlier Hessian criterion. At corank one a nonzero adjugate column spans the kernel over that fraction field. Remove its homogeneous greatest common divisor to get a primitive homogeneous vector \(v\). Every polynomial kernel vector has a polynomial multiple of \(v\): a denominator of a reduced scalar multiplier would have to divide every entry of the primitive vector. This applies separately to each of the 32 spin coordinates of \(Z\).

Let \(d\) be the degree of \(v\). A constant \(v\) is impossible, because \(C(x)v=0\bmod q\) at degree one would be a literal constant-direction annihilator of the full catalecticant. If \(d>2\), the quadratic \(Z\) is zero. If \(d=2\), write \(Z=v\epsilon\) with \(\epsilon\) constant. Then \(\Gamma Z=0\bmod q\) gives \(\Gamma(x)\epsilon=0\bmod q\), which vanishes literally at degree one and forces \(\epsilon=0\). Whenever \(Z=0\), homogeneity gives \(\Gamma Y=q\eta\) for a constant tuple \(\eta\), and hence \(Y=\Gamma\eta,\ \psi=C\eta\), an actual gradient.

## The only possible extra field and its Euler equation

If \(d=1\), write \(Z=v\xi(x)\) with \(\xi\) linear. Since \(\Gamma \xi=0\bmod q\), one has \(\Gamma\xi=q\epsilon\) and \(\xi=\Gamma\epsilon\) for a constant spinor. Lift \(v\) to homogeneous linear polynomials. Now \(C(x)v(x)=q(x)w\) for a constant vector of coefficients \(w\); thus
\[
Y=v\epsilon+\Gamma\eta,\qquad
\psi=C(x)\eta+w\,\Gamma(x)\epsilon.
\]
All cancellations of \(q\) here take place in the free polynomial ring, not the Artinian coefficient base.

The first term in \(\psi\) is the actual gradient. The remaining cubic-socle curl is \(w\wedge W\epsilon\), up to the harmless ordering sign of the two wedge factors. Here \(W\) is ordinary Clifford insertion. The pinned Euler map is \(E(R)=WT^2R-2TR\) on the curl, with \(T\) the Clifford trace. For every spinor one-form \(X\),
\[
E(WX)=18(WTX-X),\qquad TWTX=11TX.
\]
The identities were checked on all 352 one-form slots. They imply \(E(WX)=0\) only for \(X=0\). Taking \(X=\pm w\epsilon\) kills the entire extra potential term, not just its gamma trace. The first uncurled equation therefore makes \(\psi\) a gradient after imposing the ordinary Euler equation. Degrees zero and one retain the free polynomial argument; degree three is an actual gradient by the perfect cubic pairing.

At nonzero trace \(\tau\), the verified corrected-line exterior-degree-17 inputs still realize exactly the 120 top four-form values \(u\,\tau\wedge B_0\). With \(R_\psi=0\), the descendant forces all surviving four-form coefficients into that top exterior degree. A trace-zero base has zero curvature. The result identifies these finite origin fields, not propagating null polarizations.

## A control where the extra equation is necessary

The integer cubic with \(c_{000}=c_{0ii}=1\) for \(i>0\), including symmetry, has \(C(x)v(x)=-q(x)e_0\) for \(v=(x_0,-x_1,\ldots,-x_{10})\). The spatial Hessian block is \(x_0 I\), hence it has exactly one generic null kernel direction and full catalecticant. The ambient first uncurled equation really has 32 independent nongradient fields from the displayed extra term. On the same literal inputs the RTX 4090 finds rank **7,360** for the metric equation and **7,392** after appending the Rarita Euler rows. Independently verified gradient and extra columns give the matching characteristic-zero upper bounds. The [sealed operands](../results/fk_eq40_20261031/physical-fk-corrected-line-cubic-corank-one-20261119/) verify these as ordinary target fields; no source lift of the metric-only fields is claimed.

The higher-corank exceptional cubics, general nonuniform coefficients, and the frozen off-shell source gauge lift remain open.

The [subsequent quadratic-syzygy criterion](physical-fk-corrected-line-cubic-syzygies-20261119.md) also excludes free higher-corank kernels and any cubic with fewer than seven quadratic syzygies.
