# A finite regular presentation of the frozen ordinary curvature kernel

20 November 2026. The original \(H_{320}\oplus\Psi\) source has an explicit implicit-operator presentation of **all** regular polynomial curvature-null shifts, without a derivative-order cutoff on the input. The construction uses a timelike spectral projector, Lorentz transport, and a single central saturation of bounded exponent. It supplies a constrained gauge arrow for the frozen ordinary curvature kernel. It does **not** supply the independent ordinary three-form and gravitino gauge arrows, which the frozen strict relation obstructs.

## Exact projector away from the null quadric

Let \(R=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(q=p^2\), \(\mathcal D\) the matched finite PBW algebra over \(R\), and \(L\) the actual free right-\(\mathcal D\) source. Write \(A=(h,A_3)\) for the literal potential extraction, retaining the full metric, not the metric quotient. The [ordinary-kernel theorem](physical-fk-frozen-ordinary-kernel-factorization-20261119.md#the-ordinary-curvature-kernel-is-an-exact-direct-sum) gives
\[
\ker F_{\rm ord}=\operatorname{im}K_{\rm vec}\oplus M,\qquad M=\ker A.
\]
The vector arrow induces an injective ordinary polynomial metric gradient and preserves \(A_3\).

Here is a finite formula for a reference right-linear projector onto \(M\) at nonnull momentum. At the timelike reference take the literal typed \(A_*\), including the independent scale with its matched normalization. The timelike Clifford adjoint is \(D_a^\dagger=-iD_a\) for the pinned bracket \(\{D_a,D_b\}=i\delta_{ab}\). After the constant Hermitian Clifford normalization this is ordinary adjoint on a minimal Fock module. Take the positive compact-rest-frame norms on the external tensors, restricting the frame norm to the gamma-traceless subspace. The resulting Gram operator \(C=A_*^\dagger A_*\) is right-Clifford-linear and commutes with the connected timelike stabilizer. It has kernel \(\ker A_*\) by positivity. If
\[
\det(tI-C)=t^{N-r}f(t)
\]
on one minimal Fock module, define \(P_*=f(C)/f(0)\). The nonzero spectrum is annihilated by \(f\), and the zero eigenspace is fixed. Thus \(P_*\) is a projector, and the same right-Clifford formula acts on the whole regular carrier. The determinant here is finite and may equally be taken as the reduced characteristic polynomial; no numerical eigenspace choice is involved. The exact timelike data give \(N=21{,}037{,}056\), \(r=14{,}823{,}455\), and invisible-kernel dimension \(6{,}213{,}601\) on one minimal module. The value of \(r\) includes the 11 actual metric gradients, unlike the ordinary curvature rank.

For algebraic transport use \(p\mapsto a^2 g p\) with \(g\in\operatorname{Spin}(11)\). The associated PBW coefficient transport maps old generators to \(a^{-1}\) times the rotated new generators. Include an extra relative factor \(a^{-1}\) on frame input, compared with the independent scale. The literal \(D H,\Psi\) metric terms and \(D^3H,pDH,D^2\Psi\) three-form terms then transform with common target dilation factors \(1,a^2\), respectively. This preserves the exact kernel. At the reference momentum any additional stabilizer component has \(a^4=1\). Average the reference projector over the finite component quotient, retaining the connected stabilizer invariance. Each summand maps into the same kernel and fixes it, so the average remains a projector. It is defined over the coefficient field by descent, even if representatives of the components are taken over an algebraic extension.

Conjugating this averaged projector by source transport gives \(P(p)\). Stabilizer invariance makes it independent of the transport chosen. Over \(q\ne0\) the orbit map of the dilation and Lorentz group is a smooth surjective cover. The conjugated projector has regular entries on this cover and agrees on the overlap, so it descends to regular coefficients in \(R[q^{-1}]\). It is right-linear and projects onto \(M[q^{-1}]\).

## Explicit bound on the central denominator

Use the [literal source transport weights](physical-fk-frozen-source-weighted-normal-rank-20261119.md#quotient-the-three-ordinary-curvature-outputs-without-changing-smith-factors) at \(p(q)=p_*+qn_*/2\), \(q=\tau^4\). The source exponents in adapted PBW coordinates are even and range from \(-36\) to \(2\). The external multiplicities are \((-4:16,-2:144,0:145,2:16)\); the PBW factor contributes \(-2j\) on a word with \(j\) radical factors. In a projector entry, transport yields \(\tau^{\alpha_{\rm out}-\alpha_{\rm in}}\). Since the answer descends to \(q\), the surviving differences are multiples of four. The largest possible pole is therefore \(q^{-9}\). This calculation works at the generic smooth null point, or at any nonzero null momentum in its adapted chart. There are no other possible denominators, so
\[
G=q^9P\in\operatorname{End}_{\mathcal D}(L)
\]
is a regular polynomial operator over the full momentum ring, including the vertex.

The same dilation gives a finite support bound for this implicit operator. For an input generator with frame increment \(\epsilon_{\rm in}=1\) or scale increment \(0\), an output coefficient of PBW degree \(g\) and frame increment \(\epsilon_{\rm out}\) has central polynomial degree \(d\) satisfying
\[
2d+g+\epsilon_{\rm out}=36+\epsilon_{\rm in}.
\]
In the 321 free right-module columns, central momentum degree is at most **18** and weighted derivative degree at most **37**. The formula defines the polynomial matrix exactly; the large entrywise payload and its minimal pole order are not claimed computed.

## A regular right-PBW projection is impossible

The pole cannot be removed by choosing a different Lorentz- and dilation-equivariant projector. For any polynomial equivariant right-\(\mathcal D\) endomorphism, the no-pole version of the free-column weight equation is \(2d+g+\epsilon_{\rm out}=\epsilon_{\rm in}\). It permits only the two zero-derivative diagonal blocks and a one-derivative frame-to-scale block. That last block would need a Lorentz map from the irreducible gamma-traceless 320 to the derivative spinor 32, so it vanishes. The diagonal blocks are scalar identities by Schur's lemma.

Neither diagonal identity has image in the ordinary curvature kernel: the frame has a nonzero literal timelike spatial metric curvature, and the independent scale produces the nonzero conformal-metric curvature on the same chart. A fortiori neither lies in the potential-invisible kernel. Thus the only invariant polynomial right-linear endomorphism with image in either kernel is zero. Both kernels themselves are nonzero.

This also rules out a noncovariant regular right-linear projector. If one existed, conjugate it by Lorentz transport and dilation over the full momentum ring. Its orbit spans a **finite-dimensional** representation, since the operator has finitely many momentum and PBW degrees and transport preserves those bounds. Each conjugate maps into the fixed kernel and restricts to the identity there. Restriction defines an equivariant surjection from the linear span of the conjugates to the trivial one-dimensional representation generated by that identity. Complete reducibility of \(\operatorname{Spin}(11)\times\mathbb G_m\) provides an invariant preimage of the identity. That would be a nonzero invariant polynomial projector, already excluded. This proof is on the right PBW module, not a claim about arbitrary central-linear complements.

Consequently the actual ordinary curvature kernel and the literal potential-invisible kernel are each **nonsplit as regular polynomial right-PBW submodules** of the frozen free source. After inverting \(q\) they split. In the equivariant construction of \(P\), the pole order is between **one and nine**.

The separate [sharp vector-arrow retraction](physical-fk-frozen-vector-gauge-extension-20261120.md) gives a \(q^{-1}\) projector onto the ordinary vector image. The invisible reference projector can be chosen to annihilate that image, which yields a commuting pair off the quadric. It also proves the origin-square annihilator of the vector inclusion extension; this is distinct from the bound on the invisible projector.

## The saturated constrained arrow

The identities \(A G=0\), \(G^2=q^9G\), and \(G|_M=q^9I\) hold over the polynomial ring. In particular,
\[
M=(\operatorname{im}G:_L q^9).
\]
For the forward inclusion use \(Gx=q^9x\). Conversely \(q^9x=Gy\) implies \(q^9Ax=0\), and the literal potential module is central torsion-free, so \(Ax=0\). The exponent is a bound, not a claim of minimality.

Use the regular constrained domain
\[
\mathcal C=\{(x,y)\in L\oplus L:Gy=q^9x\}.
\]
Then \(K_{\rm sat}(\xi,x,y)=K_{\rm vec}\xi+x\) is a polynomial right-linear arrow with image exactly \(\ker F_{\rm ord}\). There is no division by \(q\) in its arrow. Its redundant constrained parameter is \(y\in\ker G\), since \(K_{\rm vec}\)'s literal metric gradient is injective. Writing \(\overline G=q^9I-G\) gives \(\ker G=(\operatorname{im}\overline G:_L q^9)\) by the same proof. The products \(G\overline G\) and \(\overline G G\) vanish, and any defect of the unsaturated image/kernel sequence is killed by \(q^9\).

This identifies the kernel and the induced quotient of the actual frozen ordinary source, not the ordinary component target with all conventional gauge directions. The extra constrained parameters act invisibly on \(h,A_3,\psi\); the actual nonzero three-form and gravitino gradients are still excluded. Nor is this a free unconstrained parameter tower or a base-change statement on the null shell. The source curvature rank and the separate 77-column diagnostics are unchanged.

The [null projective-dimension theorem](physical-fk-frozen-ordinary-projective-locus-20261120.md) further excludes any finite-length exact free right-PBW resolution of this same kernel, including without covariance. The constrained arrow is not ruled out, nor is a finite free cover with an infinite tower of relations.

[Exact support and rank arithmetic receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-ordinary-q-saturated-kernel-20261120/exact.json).
