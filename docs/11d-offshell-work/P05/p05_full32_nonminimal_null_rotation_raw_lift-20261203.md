# A null rotation excludes the exponential of any raw minimal gauge complement

**Result.** The proposed fixed-null construction “take a charge-equivariant raw minimal gauge complement, then multiply by \(\exp(r\theta/2)\)” cannot be covariant even for one actual null rotation. This is independent of the raw complement chosen: a fourth-power test on the metric gauge image gives a nonzero witness for every choice. The obstruction does **not** exclude extra polynomial nonminimal corrections. Their exact extension problem is written below, and every finite nonminimal-count quotient admits a covariant section.

## Which action and which sector

Use the fixed nonzero null momentum and the [actual field-quotient section](p05_full32_nonminimal_null_gauge_section-20261203.md). In this note the complexified little group acts on the polynomial complex by the standard spin action on \(\lambda,\theta\) and the dual action on \(\bar\lambda,r\). In particular \(\xi=\lambda\bar\lambda\) and \(r\theta\) are invariant. The algebraic module statement does not assert invariance of a particular real integration contour under a noncompact transformation. Let
\[
 Z=A^3,\quad G=Q_k A^2,\quad W=Z/G,\quad
 W_{\rm nm}=B^3/Q_k B^2,\quad V=\ker(\pi_W:W_{\rm nm}\to W).
\]
Both the charges and the genuine gauge are the previously specified ones. Write \(\mathscr C\) for the algebra of the 32 charges, with its active matrix and radical exterior factors. The null rotations normalize \(\mathscr C\): they fix the radical label subspace and carry active labels into active plus radical labels.

Put \(U=\exp(r\theta/2)\). It is a finite polynomial on the exterior variables, Lorentz invariant in the indicated algebraic action, and satisfies \(\widehat S_i U=U S_i\) on raw inputs. There is an equivariant **injection**
\[
 J:Z\longrightarrow W_{\rm nm},\qquad x\longmapsto[U\iota x].
\]
Indeed \(Q_k(U\iota x)=U(d_k x-(\lambda r)x/2)\) with \(d_k=Q_k|_A\). If \(Jx=0\) this Euler output must vanish. Its degree-zero term forces \(d_k x=0\); after division by the invertible odd exponential, the degree-one term forces \((\lambda r)x=0\). Contraction with the actual barred Euler vector sends \(\lambda r\) to \(\xi\), nonzero on the regular conjugate contour, so \(x=0\). No gauge-parameter bound enters this argument. The projection satisfies \(\pi_W J(x)=[x]\). In particular \(J\) does **not** descend to \(W\) by applying it to arbitrary representatives: it is nonzero on every nonzero raw gauge vector.

A section of the proposed form is \(s_U=J\rho\), with \(\rho:W\to Z\) a right inverse for the minimal gauge quotient. If it is a raw charge-module complement, the null-rotation cocycle is literally
\[
 c_t=N_t s_U-s_U N_t=J\big(N_t\rho-\rho N_t\big)
 \quad\text{in }\operatorname{Hom}_{\mathscr C}(W,V).
\]
Charge-linearity follows from the commutator with the charges and the fact that \(\rho\) intertwines them. Injectivity of \(J\) means a rotation-covariant section of this form must come from a rotation-covariant raw complement. The following witness in fact excludes any \(\rho\) in this sector, irrespective of how its charge splitting was chosen.

## The actual fourth-power obstruction

Choose \(e^2=1,\ e\cdot k=e\cdot\ell=0,\ k\cdot\ell=1\). The literal spin generator \(\Gamma(e)\Gamma(k)/2\), with \(\Gamma(e)=(\Gamma_2+\Gamma_7)/2\) in the pin, has vector action
\[
 N k=0,\qquad N\ell=e,\qquad Ne=-k .
\]
The checker verifies these identities against the two slash matrices. For the raw metric \(x_c=\ell\otimes\ell\), the tensor derivation gives \(N^4 x_c=6 k\otimes k\), nonzero. This is exactly the old metric gauge \(G_{\rm met}(3k)\), where \(G_{\rm met}(v)=k\otimes v+v\otimes k\). On the actual metric gauge image \(N^3=0\), because \(Nk=0\) and \(N^3 v=0\) on vectors. No form or spinor gauge can alter the metric component.

Here the raw component witness transfers to the minimal polynomial gauge problem, not just to on-shell cohomology. A left chain retraction for the [polynomial inclusion \(\Phi:C\to A\)](../../adynkra-11d-finite-koszul-comparison-20260913.md) can be chosen equivariant for this little group, as follows. At zero momentum split the Koszul cochains onto their cohomology in finite \(\lambda+\theta\) weights using the complex reductive Spin group. The homotopy lowers lambda degree by one and preserves the sum, hence raises theta degree by one. Perturb by the momentum wedge, which raises theta degree by one, so every homotopy-perturbation step raises theta degree by two. The induced projection \(P(k)\) onto the transferred component complex is finite and little-group equivariant. Identify its zero-momentum target with \(C\) by \(\Phi(0)\) on cohomology, using the same resolution premise. In the composite \(P(k)\Phi(k)\), the constant term is the identity and the other terms strictly raise internal weight: for \(P\) this is the perturbation grading, and for \(\Phi\) it is the [bound \(i+2r\) theta-degree formula](../../adynkra-11d-source-pairing-degree-gate-20260913.md). Thus the composite has a finite inverse on the finite component weight space. All maps in \(\Phi\) are covariant by the [curved lift covariance](../../adynkra-11d-complete-curved-resolution-proof-20260912.md) and the invariant Koszul operations. The normalized chain map \(\Psi=(P(k)\Phi(k))^{-1}P(k)\) satisfies \(\Psi\Phi=1\), is little-group equivariant, and sends actual minimal gauge boundaries to actual component gauge. The argument does not require the chain maps to be rigid-charge equivariant.

Take \(x=\Phi(x_c)\), \(w=[x]\in W\). Then \(w\ne0\), \(N^4w=0\), and \(N^4 x=\Phi(6k\otimes k)\in G\). For any raw lift \(\rho(w)=x+g\) with \(g\in G\), the metric projection of the component of the fourth power is fixed:
\[
 (\Psi N^4\rho(w))_{\rm met}
    =6k\otimes k+(N^4\Psi g)_{\rm met}=6k\otimes k .
\]
Consequently \(N^4 s_U(w)=J(N^4\rho(w))\ne0\), whereas \(s_U(N^4w)=0\). This is a splitting-independent exclusion **inside the image \(J(Z)\)**. It works at the actual field/gauge quotient, without use of a strict coordinate-linear chain section or a solution-only quotient.

## What arbitrary polynomial corrections would have to do

The full sequence for \(W_{\rm nm}\) is the pushout of the raw gauge sequence \(0\to G\to Z\to W\to0\) by \(J|_G:G\to V\). Explicitly, \(Z\oplus V\to W_{\rm nm}\), \((x,v)\mapsto Jx+v\), is surjective and its kernel is \(\{(g,-Jg):g\in G\}\). This holds for the full charge and geometric little-group actions. In particular, from one charge-equivariant \(\rho\) the general simultaneous charge section is
\[
 s=s_U+L,\qquad L\in\operatorname{Hom}_{\mathscr C}(W,V).
\]
The exact nine equations are \(c_t+N_t L-L N_t=0\). Compact averaging is possible on the finite coefficient span, but does not imply these nine equations. On the literal \(w\) above, the full problem would require
\[
 N^4 L(w)=-J\big(\Phi(6k\otimes k)+N^4(\rho(w)-x)\big)
\]
in the positive-count kernel \(V\), not in \(J(G)\). Injectivity of \(J\) supplies no retraction of \(V\) onto \(J(G)\), so the raw obstruction need not remain nonzero in this enlarged target.

In fact for every fixed cutoff of positive nonminimal count, multiplication by the truncated \(\exp((\xi+r\theta)/2)\) descends through actual gauge in the truncated quotient. Its exponent is \(Q_0\)-closed and Lorentz invariant, its projection is 1, and it intertwines all the charges. The omitted tail is in a stable decreasing count filtration. This explicitly removes the fourth-power obstruction at every finite count cutoff once the additional barred coefficients are allowed. It neither gives a polynomial all-count section nor proves that no such section exists. The remaining problem is whether the pushed-out cocycle is a coboundary by a **single finite polynomial** \(L\) satisfying all nine equations. No statement about that full locus follows from a failed choice of \(\rho\), from this raw-sector certificate, or from the formal exponential.

[Exact fourth-power receipt](p05_full32_nonminimal_null_rotation_raw_lift-20261203.json) |
[Small checker](../../../scripts/offshell11/p05_full32_nonminimal_null_rotation_raw_lift.py).
