# Exact chain descent on one algebraic spin overlap curve

**Result.** The alpha and beta sections have a regular, invertible transition on the actual pullback complex over an explicit Zariski neighborhood of the positive null point on their overlap curve. A third-order comparison determines a parameter congruence; exact division then gives the full cochain identity, including the field equation of the homotopy, at every point of that open curve. The construction is not a finite-order approximation there.

## Curve, signs, and literal operators

Fix \(\alpha=1,\ v=v_*\) in the two [off-line spin sections](p05_full32_cartan_offline_spin_overlap-20261203.md). Set \(\beta=1+t=s^2\), \(t=-2\delta\) and choose \(s=+1\) at null. In the literal slash basis \(\Gamma(v_*)=\operatorname{diag}(A,-A)\), \(A^2=-2I\). With the same fixed Weyl sign,
\[
 U=S_\alpha^{-1}S_\beta=(I+X)/s,\qquad
 U^{-1}=(I-X)/s,\qquad
 X=\begin{pmatrix}0&-A\\-t A/2&0\end{pmatrix},
 \qquad X^2=-t I.
\]
The checker multiplies the two sections over \(\mathbb Q[s,s^{-1}]\), not at a sample: both transport the slash, preserve the spinor pairing, and give the indicated inverse and opposite block including the factor \(-2\). The resulting inverse-coordinate pullback \(P_U\) commutes with the differential and with the restriction \(\pi\); the spin action preserves the vector ideal and the vector-plus-bivector ideal. These are identities with \(s\) a variable.

Write \(N_A,N_B\) for the geometric derivations with **positive** \(X\) on the gravitational and Cartan coordinates. Thus if a spin matrix is \(\exp X\), its inverse-coordinate pullback is \(\exp(-N)\). Restore the sealed corrected generator by adding the ordered active-radical term
\[
 N=N'+\tfrac12 T_{\mu i}h^{ik}S_kR_\mu(\delta).
\]
This is the geometric generator to all orders on the line, not just at \(\delta=0\). Indeed in unreduced theta notation the right and left expressions are \(D_a=\partial_a-h\theta_a,\ S_a=\partial_a+h\theta_a\) and \(D_r=\partial_r-\delta h\theta_r,\ R_r=\partial_r+\delta h\theta_r\), using the opposite-label metric. In \(S_kR_\mu-D_kD_{r,\mu}\) the double derivative and double theta terms cancel. Normal ordering the cross terms gives the literal upper block \(T\) and lower block \(-\delta hT^{\mathsf T}h\), as verified on all coefficients. This binds the unremoved generator to the same \(X(t)\) used in the exact transition.

Let \(L\) be the sealed relative two-degree presentation, tensored with the 256-dimensional left active factor. Its differential on a source parameter is \(\delta^m e\), where \(m=2\) on the vector and scalar and \(m=1\) on the two spinors and the 36. Use the graded tensor differential; on an active monomial of odd parity the displayed parameter relation has the opposite overall sign, or equivalently one can rephase its field basis. Let \(f:L\to B\) be the sealed cochain readout. From the saved \(N'f-fn'=\partial B'\) and \(Rf-fq=dH-Hd\), the actual choices for the raw generator and comparison are
\[
 n=n'+\tfrac12T_{\mu i}h^{ik}s_kq_\mu,\qquad
 B_{\rm raw}=B'-\tfrac12T_{\mu i}h^{ik}S_kH_\mu,\qquad
 N_Bf-fn=\partial B_{\rm raw}.
\]
Here \(s_k\) denotes an active charge, not the curve coordinate. Strict active intertwining and \(dS_k=-S_kd\) fix the indicated minus sign. The signed normal entries and all differential powers are retained in the relative matrices. No first-homotopy, bracket or sample solve is replayed.

## An exact relative map from a finite jet

Work on \(s(s+1)\ne0\). Then \(\delta=(1-s)(1+s)/2\) and \(s=+1\) is the unique root in this open set. Put
\[
 \phi=1-t/3+t^2/5=1+2\delta/3+4\delta^2/5 .
\]
Modulo \(\delta^3\), direct multiplication of the terms up to \(X^5\) gives \(U=\exp(\phi X)\). The scalar and \(X\) coefficients are both \(1-t/2+3t^2/8\). This is the spin branch fixed at \(s=1\). It induces the cochain jet \(P_U=\exp(-\phi N)\) by the tensor action.

In degrees 2 and 3 the bounds from the nilpotent reduction are \(N^{36}=0\bmod\delta\) and \(n^3=0\bmod\delta\). The ambient bound uses the spin-coordinate derivation on homogeneous lambda degree at most 3 and at most 32 exterior theta factors. The relative bound uses the signed radical-count ranges of length three on both degrees. Hence \(N^{108}=n^9=0\bmod\delta^3\). Use the **exact** relative polynomial on both degrees
\[
 M=\sum_{k=0}^8 \frac{(-\phi)^k}{k!}n^k .
\]
It has the required relative jet, but its entries are **not truncated**. The same polynomial in the exact two-degree endomorphism gives \(d_L M_s=M_e d_L\) identically, including every shifted target-row power. This avoids losing a coefficient at the shorter rows when dividing by \(\delta\). Since \(M\bmod(s-1)\) is unipotent, \(\det M_s(1)=1\). The determinants on the two degrees coincide after conjugation by \(d_L\) with \(\delta\) inverted, hence coincide as regular functions. The open neighborhood is
\[
 \mathcal U=\operatorname{Spec}\mathbb Q[s,1/(s(s+1)D(s))],\qquad
 D(s)=\det_{L^2}\!\left(\sum_{k=0}^{8}(-\phi)^k n_s^k/k!\right).
\]
This formula specifies the unit without expanding a determinant on the entire active tensor factor. It contains \(s=1\) and does not invert \(t\) or \(\delta\).

## Exact division and actual pullback inverse

Define \(P(z)=\sum_{k=0}^{107}(-\phi)^k z^k/k!\). Use the finite divided difference
\[
 B_{\rm jet}=\sum_{k=1}^{107}\frac{(-\phi)^k}{k!}
                 \sum_{i+j=k-1} N_B^i B_{\rm raw} n^j .
\]
The signed telescoping check is an exact word identity before reduction:
\[
 P(N_B) f - fP(n)=\partial B_{\rm jet}.
\]
Modulo \(\delta^3\), \(P(N_B)=P_U\) in the two required degrees, and \(P(n)=M\). Thus this congruence holds for the actual parameter readout on all sources, without a new evaluated rank panel. It is not used as a surrogate for the full field equation.

For each source choose \(b=B_{\rm jet}(s_{\rm par})\), where \(s_{\rm par}\) is the source parameter and basis signs are fixed so \(d_Ls_{\rm par}=\delta^m e\). Set \(Z=(P_U f-fM)(s_{\rm par})\) and \(Y=(P_U f-fM)(e)\), using the **exact** \(U,M\). Then \(Z-db=0\bmod\delta^m\) for both \(m=1,2\), with a spare order in the input congruence. Define
\[
 q=(Z-db)/\delta^m,\qquad
 \delta^m(dq-Y)=dZ-\delta^mY=0 .
\]
The Cartan cochains are torsion-free over the curve, since the defining ideals are momentum-independent and cochains are obtained by scalar extension. Consequently \(q\) is regular by the congruence and \(dq=Y\) exactly by cancellation. This gives a regular \(B\) with parameter columns \(b\) and field columns \(q\) and the full identity \(P_Uf-fM=\partial B\). No singular factor appears in the resulting columns. In fact \(q-B_{\rm jet}(e)\in\delta^{3-m}B^2\), so both degrees specialize to the earlier finite divided difference at null. The relative map specializes to the same finite exponential there.

Choose \(\widetilde B\) using the sealed identity and Cartan-power sections of \(\pi\) in degrees 1 and 2. These lifts are linear over the curve. Then
\[
 (x,l)\mapsto(P_Ux-\partial\widetilde B\,l,\ Ml)
\]
maps the actual constraint \(\pi x=f(l)\) to itself, since \(\pi\partial\widetilde B=P_Uf-fM\). Its inverse uses \(l=M^{-1}l'\) and \(x=P_U^{-1}(x'+\partial\widetilde B\,l)\), which satisfies the same pullback constraint. Both commute with the full differential, so genuine \(dJ^2\) is preserved in both directions on arbitrary fields, without imposing \(d_A x=0\).

The construction relates the two marked charts on \(\mathcal U\) only. It does not prove descent on their full multidimensional overlap, compatibility with a third chart, a Lorentz-equivariant kinetic, or a spectrum.

[Exact receipt](p05_full32_cartan_algebraic_overlap_curve-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_cartan_algebraic_overlap_curve.py).
