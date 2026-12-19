# The global normal filtration of the selected frozen \(F\) equations

20 November 2026. On every polynomial thickening \(q^n=0\) of the eleven-dimensional mass shell, the physical part of the composed frozen equations comes entirely from the same reduced-shell extension. All higher normal layers in the composed cokernel are canonically those of the ordinary source extraction alone. This holds over the whole quadric, including the momentum vertex. It gives neither a global central splitting at the vertex nor an independent ordinary matter gauge map \(K\).

## 1. Exact source kernel before choosing a chart

Let \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(q=p^2\), \(S_n=S/(q^n)\), \(F:H\to P\) the unchanged ordinary curvature extraction, and \(E:P\to Q\) the selected equation operator. These are free central PBW coefficient modules. Selection means the ordinary Euler and Bianchi equations, unchanged matter descendant and the additional polynomial metric selector. As in the [global uncurled comparison](physical-fk-global-uncurled-shell-20261120.md), both gravity laws hold modulo actual polynomial gradients for this curvature image on the normal thickenings. Write \(F_n,E_n\) for base change, and \(\mathcal T=\ker E_1\).

The [global shell computation](physical-fk-frozen-global-selected-null-surjectivity-20261119.md) gives \(\ker E_n=q^{n-1}\mathcal T\) and surjectivity of \(F_1\) onto \(\mathcal T\) from \(\ker(E_1F_1)\). Here \(q^{n-1}\) means the canonical embedding \(S_1\hookrightarrow S_n\), not scalar multiplication within \(S_1\). Freeness makes that embedding injective on the source and ambient curvature tensors. Therefore
\[
\begin{aligned}
\ker(E_nF_n)&=\ker F_n+q^{n-1}\ker(E_1F_1),\\
\ker F_n\cap q^{n-1}\ker(E_1F_1)&=q^{n-1}\ker F_1.
\end{aligned}
\]
For the first equality, extract the physical curvature of an element of \(\ker(E_nF_n)\). It is \(q^{n-1}t\) for a unique \(t\in\mathcal T\); subtract \(q^{n-1}\) times an actual reduced-shell source lift of \(t\). The remainder lies in \(\ker F_n\). For the second equality, apply \(F_n\) to \(q^{n-1}x_1\) and use injectivity of the ambient embedding. These identities do not equate \(\ker F_n\) with the reduction of the regular kernel.

In particular the physical quotient is \(\ker(E_nF_n)/\ker F_n\simeq\mathcal T\). Under ordinary reduction from \(S_{n+1}\) to \(S_n\) the induced physical transition is **zero**, even at the vertex. Under the embedding \(S_n\xrightarrow{q}S_{n+1}\) it is **the identity** under these identifications. No choice of gauge-invisible source correction can convert the former into a nonzero normal deformation.

## 2. Higher torsion layers are inherited, not new physical modes

Write \(C_f=\operatorname{coker}f\) and \(X[q^n]=\operatorname{Ann}_X(q^n)\). Because \(E\) is polynomially injective, the exact central and right-PBW sequence is
\[
0\longrightarrow C_F\xrightarrow{E}C_{EF}\longrightarrow C_E\longrightarrow0.
\]
The [exact-shell torsion comparison](physical-fk-frozen-selected-equation-torsion-extension-20261120.md) proves \(C_E[q^n]=C_E[q]\simeq\mathcal T\) and surjectivity of \(C_{EF}[q]\to C_E[q]\). Those assertions determine the extension at every higher \(n\). In fact, let \(x\in C_{EF}[q^n]\). Its image in \(C_E\) lies in \(C_E[q]\) and already has a lift \(y\in C_{EF}[q]\). Thus \(x-y\in C_F[q^n]\), and
\[
C_{EF}[q^n]
  \cong C_F[q^n]\mathop{+}_{C_F[q]}C_{EF}[q].
\]
The notation on the right means the quotient of the direct sum by the common, oppositely embedded \(C_F[q]\). The map is ordinary addition into \(C_{EF}[q^n]\); its only kernel is this common submodule.

Consequently, for every \(n\ge2\), the inclusion gives the canonical isomorphism
\[
\frac{C_F[q^n]}{C_F[q^{n-1}]}
 \ \xrightarrow{\ \sim\ }\
\frac{C_{EF}[q^n]}{C_{EF}[q^{n-1}]} .
\]
Also \(qC_{EF}[q^n]=qC_F[q^n]\). Thus the two higher filtrations agree **as modules**, not just in a Smith length on the punctured cone. The previously known smooth-normal result of **256 added simple factors** and no change in pre-existing higher exponents is consistent with this global identity. It supplies no new bound on possible ordinary \(C_F\) torsion supported at the vertex.

All these maps commute with the right superderivative action. A section of \(C_{EF}[q^n]\to C_E[q]\) must land in \(C_{EF}[q]\), because \(q\) kills its domain. Thus any higher section would split the original simple-support sequence. The already verified right-PBW nonsplitting therefore holds at **every** \(n\). The [central nonsplitting proof](physical-fk-frozen-central-null-nonsplitting-20261120.md) settles the exact-shell question negatively even at the completed vertex. By the same argument the global central nonsplitting propagates to every normal order.

## 3. Arbitrary central base change has an exact reachability test

For a central \(S\)-module \(B\), tensor the cokernel sequence. Since \(C_E\) has the free resolution \(0\to P\to Q\to C_E\to0\), the relevant part is
\[
0\to \operatorname{Tor}_1^S(C_F,B)
 \to \operatorname{Tor}_1^S(C_{EF},B)
 \to \ker(E\otimes B)
 \xrightarrow{\ \delta_B\ } C_F\otimes B .
\]
For either map \(f=F\) or \(f=EF\), its first Tor module is canonically \(\ker(f\otimes B)/\operatorname{im}((\ker f)\otimes B)\). This follows by factoring \(f\) through its image, tensoring its image presentation, and using freeness of the ambient target. Under these identifications the middle arrow is literal curvature extraction. Explicitly \(\delta_B\) is the image of the solution vector in \((P/\operatorname{im}F)\otimes B\). Thus the reachable physical outputs on any \(B\) are exactly \(\ker\delta_B\), without assuming that the new kernel is the base change of the regular kernel. For \(B=S_n\) the boundary is zero by Section 1. On other nonflat vertex modules the formula gives a test, not an automatic surjectivity claim.

## 4. The ambient zero-momentum fibre has exactly 4,026 unreachable directions

Take \(B=k=S/(p_0,\ldots,p_{10})\). This section concerns \(E\otimes k\) on the ambient curvature coefficient tensors, **before** demanding that they come from potentials. This is different from \(\mathcal T\otimes_{S_1}k\) and from a physical polarization count. At \(p=0\) every literal curvature extraction has a central momentum factor, so \(F\otimes k=0\), even with completely unrestricted source coefficients. The boundary \(\delta_k\) is the inclusion of the ambient equation kernel into the ambient tensor space \((P/\operatorname{im}F)\otimes k=P\otimes k\).

The algebraic Einstein and Riemann Bianchi equations leave the 1,144-dimensional ordinary Weyl tensor. The [polynomial metric selector](physical-fk-frozen-null-generator-line-lifts-20261119.md#the-two-homogeneous-source-packets) has only \(D_\alpha\mathsf R=0\) at \(p=0\), because its term linear in \(R_\psi\) has an explicit momentum factor. The charge algebra at that point is the 32-variable exterior algebra, and the common insertion annihilator is its top exterior degree. Hence the metric kernel has exactly **1,144** directions, all at PBW degree 32 and independent of the matter kernel.

For matter, the differential Bianchi and Maxwell Euler rows vanish at \(p=0\). The ordinary Rarita Euler row still says \(T R_\psi=0\), with \(T\) the Clifford trace. The unchanged descendant relates \(\nabla G\) to the image of the constant injective map \(W^2\) on that trace-free spinor two-form. Thus \(R_\psi\) is uniquely determined by \(G\) when a solution exists, and the one-derivative constraint on \(G\) is precisely annihilation by the complement of \(W^2\ker T\) in the spinor-four-form. That complement is the verified \(9,152\)-dimensional linear relation space \(N\) of the [selected right-charge presentation](physical-fk-selected-null-right-charge-presentation-20261119.md). The invertible conversion from \(D\) to \(\nabla=C^{-1}D\) is already included in that relation pairing.

Pair the degree-\((32-j)\) exterior coefficients of \(G\) with degree-\(j\) charge words by taking the coefficient of the exterior volume in their wedge. Left insertion is dual to right insertion in the paired word, since \(u\wedge(D_\alpha\wedge\omega)=(u\wedge D_\alpha)\wedge\omega\). Hence the space of allowed \(G_{32-j}\) is exactly the dual of degree \(j\) in
\[
\frac{\Lambda^4V\otimes\Lambda^\bullet\Sigma}
     {N\cdot\Lambda^\bullet\Sigma}.
\]
Indeed each constraint annihilates all right multiples of the linear relation, and the pairing is perfect. The previously verified exterior quotient has dimensions \(330,1408,1144\) in degrees zero, one, and two. Its verified degree-three kernel is zero, and generation in exterior degree zero excludes all higher degrees. No additional ambient matter coefficient remains, since a solution with \(G=0\) has \(W^2R_\psi=0\) and hence \(R_\psi=0\).

| Independent zero-momentum ambient solution block | PBW exterior degrees | Dimension |
|---|---|---:|
| Metric Weyl alone | \(\mathsf R:32\) | 1,144 |
| Four-form alone | \(G:32\) | 330 |
| First mixed matter block | \(G:31,\ R_\psi:32\) | 1,408 |
| Second mixed matter block | \(G:30,\ R_\psi:31\) | 1,144 |
| **Total, all excluded by \(\delta_k\)** | | **4,026** |

In comparison, the abstract fibre \(\mathcal T\otimes_{S_1}k\) has dimension 2,882 from the minimal central generator count. Its natural evaluation into \(\ker(E\otimes k)\) is zero: every polynomial-shell solution has an actual frozen source lift, and its literal curvature vanishes after evaluation at \(p=0\). Thus neither taking the ambient kernel nor tensoring the abstract solution module can stand in for taking the reachable physical curvature at the vertex. Equivalently, the first Betti number of the localized ambient equation cokernel \(C_E\) at the origin is exactly \(4,026=\dim_k\operatorname{Tor}_1^S(C_E,k)\), whereas none of those equation-kernel directions are in the image of the specialized extraction. This calculation does not impose a different ambient extension of the reverse uncurled gravity law, which was proved equivalent over the polynomial normal thickenings, not over arbitrary vertex modules.

The [finite matrix replay](../scripts/fk/seal_frozen_global_normal_torsion_filtration.py) checks the additive length and higher-layer formulas in mixed-basis exact examples, includes a control where reduced reachability fails, and verifies 15,904 signs of the origin exterior pairing. Its [receipt](../results/fk_eq40_20261031/physical-fk-frozen-global-normal-torsion-filtration-20261120/sealed.json) authenticates the normal-support, lift, literal-selector and presentation inputs. The module identities themselves follow from the proof, not from those small examples.
