# Rational generic submodule of the Cartan pullback

**Result.** In the gamma-traceless two-form-spinor model of \(I_3\), the image of the coefficient contraction kernel in the **actual** Cartan field/gauge quotient is a rational, proper, charge- and little-group-invariant submodule. Its codimension is at least \(233\,2^{32}\), and its dimension is at least \(1065\,2^{32}\). It extends by saturation on the torsion-free field/gauge sheaf. This is not a splitting of that sheaf, a null specialization of the coefficient projector, or a smaller off-shell carrier certificate.

## Coefficient model and the actual gauge quotient

Use the equivariant identification \(I_3\simeq\ker c\), where \(c(T)_b=\gamma^a T_{ab}\) on \(\Lambda^2 V^*\otimes S\), and \(\gamma(a)\gamma(b)+\gamma(b)\gamma(a)=2g(a,b)\). This audit uses the \(B_5\) identification \(I_3=V_{\omega_2+\omega_5}\) as input, not a new character count. If the identification is first verified geometrically, it is rational: the Hom of rational algebraic Spin representations commutes with field extension, and a nonzero rational Hom between these geometrically irreducible equal-dimensional modules is an isomorphism. Rescaling the identification does not change the contraction kernel. The signed Clifford model uses the rational form of this representation.

Put \(q=p^2\ne0\), \(W=p^\perp\), and \(\gamma^\perp_a=\gamma_a-p_a\gamma(p)/q\). The vector-spinor \(u_b=p^a T_{ab}\) obeys \(p^b u_b=0\) and \(\gamma^b u_b=0\), by antisymmetry and \(c(T)=0\). Conversely, given transverse gamma-traceless \(u\), define
\[
 T_{ab}=\frac{p_a u_b-p_b u_a}{q}
      -\frac{\gamma^\perp_a\gamma(p)u_b-\gamma^\perp_b\gamma(p)u_a}{8q}.
\]
The second term is transverse and does not change \(p^aT_{ab}\). The first term has gamma trace \(\gamma(p)u_b/q\). For \(v=\gamma(p)u\), transverse Clifford anticommutation gives \(\gamma^a v_a=0\). The gamma trace of \(\gamma^\perp_a v_b-\gamma^\perp_b v_a\) is \((10-2)v_b\), so the displayed \(T\) has zero gamma trace and contracts to \(u\). The transverse vector-spinor trace is onto \(S\) via \(s\mapsto\gamma^\perp_b s/10\). Thus the contraction has rank \(10\cdot32-32=288\) and kernel rank \(1408-288=1120\). Only \(q\), 8 and 10 are inverted here; no normalized timelike vector or square root enters.

Let \(T_\theta=\Lambda^\bullet S_\theta\), \(L=\dim T_\theta=2^{32}\), \(M=I_3\otimes T_\theta\), \(G=d_p(I_2\otimes T_\theta)\), and \(K_p=\ker\iota_p\) on \(I_3\). By the [actual non-null pullback retraction](p05_full32_cartan_finite_atlas-20261203.md), the quotient is \(E=M/G\), equivariantly for the physical charges and Spin. Equivalently the non-null relative degree-two-to-three map is invertible, so a genuine gauge parameter makes the relative field zero, and residual gauge then comes precisely from \(I_2\). Use
\[
 U=\frac{(K_p\otimes T_\theta)+G}{G},\qquad
 E/U \simeq
 \frac{\ker(\gamma:W^*\otimes S\to S)\otimes T_\theta}
      {(\iota_p\otimes1)G}.
\]
Individual charges act on theta alone on the ideal, preserve the coefficient subspace, and preserve gauge by the signed chain relation. The little group preserves \(\iota_p\) and the gauge image. In fact \(\iota_{gp}(gT)=g\iota_p(T)\) gives covariance of the whole family. These statements hold before imposing equations. Neither the raw coefficient projection nor the contraction to the **unquotiented** target is assumed to descend. The displayed quotient by the contracted gauge is essential.

The entire gauge image has dimension at most \(55 L\): \(I_2\) has dimension \(517-462=55\) in the [restriction receipt](p05_full32_cartan_restriction_rank-20261203.json). Hence
\[
 \dim U\ge(1120-55)L,\qquad \dim(E/U)\ge(288-55)L.
\]
The veto is rational, not just a chiral submodule seen after a field extension. It is a veto on the unrestricted pullback only. A direct complement after gauge is not asserted.

## Saturated field extension

On \(D(q)\) the preceding \(U\) and \(E/U\) are vector bundles. Indeed the coefficient kernel has constant rank by the explicit right inverse; the ranks of \(G\) and of \((\iota_p\otimes1)G\) are geometrically constant by Spin and the simultaneous \((\lambda,\theta)\) dilation that transports \(d_p\) to \(d_{s^2p}\). Dilation also transports the contraction kernel, since \(\ker\iota_{s^2p}=\ker\iota_p\). This geometric orbit argument concerns ranks only; it does not require a rational choice of \(s\) in any map. Constant-rank maps on the reduced base give the stated subbundle and quotient.

On punctured momentum space, let \(\mathscr E_{\rm tf}\) be the [descended gauge quotient](p05_full32_cartan_finite_atlas-20261203.md) modulo its sheaf torsion. Set \(\mathscr U^{\rm sat}=\mathscr E_{\rm tf}\cap U_{\rm gen}\) inside the generic fibre. Equivalently take the kernel of \(\mathscr E_{\rm tf}\to j_*(E/U)\) for \(j:D(q)\hookrightarrow X\). Equality follows from torsion-freeness of \(E/U\) on \(D(q)\). On affine charts this is the intersection inside the fraction-field module, a finite submodule of a finite module; the quotient embeds in the complementary generic quotient and is torsion-free. The kernel commutes with flat pullback here, by the localized formula, so its Spin covariance follows from that on \(D(q)\). The charge actions preserve torsion and the kernel for the same reason. Torsion-free does not imply locally free on the higher-dimensional base. No assertion is made that the operation commutes with restriction to a null fibre, or that the \(1/q\) coefficient splitting has a null limit.

## A single pinned membership gate locates the ordinary wave

Over the pinned DVR \(R\), form the saturation \(U_R=E_R\cap U_{\operatorname{Frac}R}\) **on that trait**, without assuming non-flat restriction of the global saturation. The [pinned first normal](p05_full32_cartan_first_normal_naturality-20261203.md) gives \(H^3(J_R)=0\), so the actual field quotient \(E_R\) injects by its equation map \(D\) into a free module and is free. On this trait no field torsion is discarded. Let \(S_R\) be the [sealed saturated equation target](p05_full32_cartan_saturated_equation_target-20261203.md). Then \(D_{\operatorname{Frac}R}:E_{\operatorname{Frac}R}\to S_{\operatorname{Frac}R}\) is an isomorphism and \(\delta S_R\subset D(E_R)\). Define
\[
 S_U=S_R\cap D_{\operatorname{Frac}R}(U_{\operatorname{Frac}R}),\qquad
 D_U:U_R\longrightarrow S_U,\qquad D_Q:E_R/U_R\longrightarrow S_R/S_U.
\]
These are matched field/equation sub- and quotient presentations on the trait. Both pairs have free source and target of equal rank. Since \(D\) is injective, \(D(E_R)\cap S_U=D(U_R)\). Thus \(\delta S_U\subset D(U_R)\), and \(\delta(S_R/S_U)\subset\operatorname{im}D_Q\). The two presentations have only unit and simple normal elementary factors and their positive counts add to 256. The snake lemma after null reduction identifies the sub- and quotient waves as \(W_0\cap (U_R/\delta U_R)\) and \(W_0/(W_0\cap (U_R/\delta U_R))\), respectively, where \(W_0=\ker D_k\) in \(E_R/\delta E_R\). For this claim, the connecting map from the quotient wave to \(\operatorname{coker}(D_U)_k\) is zero: \(\operatorname{coker}(D_U)\hookrightarrow\operatorname{coker}(D)\) is injective before reduction and both cokernels are killed by \(\delta\). Their reductions therefore preserve this injection.

This intersection is stable under all specialized charges since the saturation and equation map are compatible with the actual charges. At null the sixteen active charges generate a full matrix algebra of simple dimension 256 over an algebraic closure. Since \(W_0\) is exactly 256-dimensional, the intersection is either \(0\) or \(W_0\). A literal test on **one** nonzero archived physical class therefore determines which presentation retains the entire ordinary wave and its simple normal orders on this trait. Test its class in \(E_R/(U_R+\delta E_R)\), with the genuine parameter relation. For instance, compute an integral saturated chart from the generic contracted ideal map modulo contracted gauge; the relative slot must be eliminated using the actual pullback relation before comparing lattices. A naive calculation with \(\iota_k\) on a chosen coefficient representative is insufficient. No membership value has been computed here.

For either candidate, a carrier claim still requires generic simplicity under the *combined* charges and little group on that specific subquotient, an equivariant regular field and equation presentation across the null locus with the specified gauge, and compatibility of the surviving ordinary wave/readout. If a kinetic claim is intended, an actual pairing and symbol are further tests. The trait dichotomy provides none of those globally, and the original rational veto does not choose between the two trait cases.
