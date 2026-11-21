# The strict flat gauge image has a seventeenth-power vertex bound

19 November 2026. The unchanged source reaches the entire strict flat three-form target at fixed quotient metric on the punctured null cone. The new global statement on the **full** exact shell is
\[
\mathfrak m^{17}\mathcal N\ \subseteq\ \mathcal N_1\ \subseteq\ \mathcal N,
\]
where \(\mathcal N\) is the polynomial strict flat matter kernel, \(\mathcal N_1\) is its actual frozen source image, and \(\mathfrak m\) is the momentum ideal. An exact boundary map identifies what must be computed to decide the remaining vertex discrepancy. This is a statement about the strict flat image, not the whole independent ordinary matter gauge target or the selected physical null polarization module.

## A gauge-image boundary without local division

Let \(S=k[p_0,\ldots,p_{10}]\), \(q=p^2\), and use free central PBW modules throughout. Use the literal Riemann **output** as the metric coordinate, so there is no extra base-change assumption about a potential quotient at the vertex. Write
\[
\Phi=(\mathsf R(h),A_3),\qquad U=1\oplus L,\qquad F_{\rm ord}=U\Phi .
\]
Here \(L\) takes the literal four-form and derived gravitino curls of the three-form potential. It is polynomially injective. The [strict projection theorem](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) gives \(\ker L_{q^n}=q^{n-1}\ker L_q\), globally, for all \(n\ge1\). Put \(C_\Phi=\operatorname{coker}\Phi\) and \(\mathcal N=\ker L_q\). An exact ordinary flat source modulo \(q^n\) must have zero Riemann output and a literal matter output \(q^{n-1}a\) with \(a\in\mathcal N\). This identifies the possible last-layer values with
\[
\begin{aligned}
\mathcal N_n
&=\ker\left(\mathcal N\xrightarrow{\delta_n}C_\Phi/q^n C_\Phi\right),\\
\delta_n(a)&=q^{n-1}[(0,\widetilde a)]\bmod q^n C_\Phi ,
\end{aligned}
\]
where \(\widetilde a\) is any polynomial lift. In particular
\[
0\longrightarrow\ker\Phi_{q^n}\longrightarrow\ker (F_{\rm ord})_{q^n}
\longrightarrow\mathcal N_n\longrightarrow0 .
\]
No inverse momentum or division in the truncated ring enters this formula. The boundary vanishes exactly when \(q^{n-1}(0,\widetilde a)\) belongs to \(\operatorname{im}\Phi\) modulo \(q^n\). Equivalently, \(\delta_1(a)\) must lie in the reduction modulo \(q\) of \(C_\Phi[q^{n-1}]\). This shows \(\mathcal N_1\subseteq\mathcal N_2\subseteq\cdots\) and isolates the extra information needed for the vertex.

There is also a useful intrinsic interpretation. The exact composition sequence is
\[
0\longrightarrow C_\Phi\longrightarrow C_F\longrightarrow C_U\longrightarrow0 .
\]
Its boundary for multiplication by \(q^n\) is precisely \(\delta_n\) after identifying \(C_U[q^n]=C_U[q]\) with \(\mathcal N\). In detail, for \(a\in\mathcal N\), choose \(b\) with \(U(0,\widetilde a)=qb\). Then \(b\) represents the strict torsion class. In \(C_F\), \(q^n[b]\) is the image of \(q^{n-1}[(0,\widetilde a)]\) under \(U\). Hence the strict torsion classes that lift to \(C_F[q^n]\) are exactly \(\mathcal N_n\). The known smooth central splitting is consistent with this; it does not show the same global splitting at the vertex.

## Support and pole bound for the whole strict flat target

At the reference null momentum the [full strict flat target](physical-fk-frozen-complete-null-flat-source-image-20261119.md) is attained in grades **23, 25, 27, 29, 31** at zero quotient metric. The actual source columns in grade \(g\) have normal weight \(\alpha=-g-1\). The source weight table has \(\alpha=b-2r\), \(b\in\{-4,-2,0,2\}\), for radical exterior degree \(r\). Thus the literal preimages on these grades can be chosen with \(r\ge10\) in the boost-adapted antisymmetrized PBW basis. This holds whether or not the scale leg is retained. The target and the source decomposition are homogeneous on the reference fibre, so the section may be chosen separately in each grade. Zero quotient metric there is exactly zero Riemann.

Choose such a coefficient-linear reference section on \(\mathcal N\) at the reference point, extend it linearly from the ambient three-form, and average over the Spin centre. For a chart \(a=p\cdot n_*=t^2\ne0\), transport it by the combined boost and null shear from the [refined chart proof](physical-fk-frozen-null-refined-lift-bound-20261119.md). The forward spin matrix is \(t\Pi_+ +t^{-1}(\Pi_-+H(v))\); radical columns are the plus space. The [verified transverse Clifford pencil](physical-fk-frozen-null-supported-lift-bound-20261119.md) makes the \(k\)-row shear minors divisible by \((v^2)^{\max(0,k-8)}\). On the exact cone \(v^2=-2ab\), so these divisors are available in the chart ring.

For \(r\ge10\) radical slots, \(j\) active slots and \(k\le\min(r,16-j)\) shear columns, the combined Laurent exponent in \(t\) is bounded below by
\[
r-j-2k+2\max(0,k-8)=r-j-2\min(k,8)\ \ge\ r-24\ \ge -14 .
\]
The external frame contributes at most an additional pole of order three in \(t\); the scale has none. Thus the forward source transport restricted to the actual section needs at most **17** inverse powers of \(t\). The inverse ambient three-form transport on Weyl PBW coefficients needs at most **18**: sixteen from the spinor exterior power and two from the vector exterior power. Each bound uses the combined chart matrices, not separate estimates for boost and shear. The product has pole at most 35 in \(t\). The averaged section is even in \(t\), so multiplying it by \(a^{17}\) clears the pole in the actual exact-shell coordinate ring.

For any polynomial \(a_0\in\mathcal N\) this produces an actual source lifting \((p\cdot n_*)^{17}a_0\) with zero Riemann. The identity continues across the chart divisor because the exact-shell coefficient ring is a domain; the PBW basis changes are polynomial. Covariance transports the same bound to all null chart forms. Their seventeenth powers span the full degree-17 exact-shell ring by the [harmonic pairing proof](physical-fk-frozen-null-refined-lift-bound-20261119.md#use-the-entire-null-orbit-of-chart-forms). They generate \(\mathfrak m^{17}\), proving the inclusion. The [sealed support and pole replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-gauge-vertex-bound-20261119/sealed.json) binds the original source image ranks, weighted support and chart identities.

## Consequences and limits

Each \(\mathcal N/\mathcal N_n\) is a finite vertex module killed by \(\mathfrak m^{17}\). The boundary gives the exact quotient, without assuming it vanishes. For example, in a separate elementary control \(S=k[x,q]\), \(\Phi=(x,q^e)\) and \(U=q\), the smooth split away from \(x=0\) is exact but the global image in the last layer is \((x)\) for \(n\le e\) and all of \(k[x]\) for \(n\ge e+1\). This is not a counterexample for the frozen map. It checks why discarding the boundary can give a wrong global answer even with a correct punctured-cone split.

The finite-bound result narrows the remaining exact-shell gauge image problem. It neither determines the ranks of the remaining vertex boundaries nor supplies the independent off-shell ordinary gauge map.

The unchanged source lifts [every pure top-volume flat three-form](physical-fk-frozen-flat-top-volume-gauge-20261119.md). It also lifts the [entire quadratic PBW degree-31 target](physical-fk-frozen-flat31-quadratic-target-20261119.md), of dimension 3,552. That result includes the 3,520-dimensional part with fewer radical factors, not only the 32-dimensional full-radical spinor. No pure PBW degree-31 target exists in momentum degrees zero or one. Other vertex sectors are not decided by these lifts.

The [quadratic PBW degree-30 calculation](physical-fk-frozen-flat30-quadratic-target-20261119.md) classifies 31,461 target dimensions. It gives a complete scalar lift and exact leading lifts for the two larger representations through PBW degree 28. It does not decide their lower literal rows or the whole degree-30 image.
