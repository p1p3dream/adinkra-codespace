# Global ordinary component gauge quotient by curvatures

19 November 2026. This is the target on independent ordinary component potentials. It provides a polynomial comparison object for physical \(F,K\); it does not lift that target to the frozen geometric source.

Let \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\) and \(R=S/(p^2)\), with the fixed flat metric. For either ring \(A\), put
\[
\begin{aligned}
P&=A\otimes(\operatorname{Sym}^2 V^*\oplus\Lambda^3 V^*\oplus (V^*\otimes\Sigma)),\\
K_{\rm comp}(\xi,B,\epsilon)&=(p\odot\xi,\ p\wedge B,\ p\epsilon),\\
F_{\rm comp}(h,A_3,\psi)&=(\mathsf R(h),\ p\wedge A_3,\ p\wedge\psi).
\end{aligned}
\]
Here \(p\odot\xi=p\otimes\xi+\xi\otimes p\), and the Riemann symbol in the two exterior pairs is
\[
 \mathsf R_{ab,cd}=p_a p_c h_{bd}-p_b p_c h_{ad}-p_a p_d h_{bc}+p_b p_d h_{ac}.
\]
Denote by \(Z\) the space of polynomial curvature fields with ordinary algebraic symmetries and differential Bianchi identities, with no Euler conditions imposed. The independent-field sequence
\[
 (\xi,B,\epsilon)\ \xrightarrow{K_{\rm comp}}\ P\ \xrightarrow{F_{\rm comp}}\ Z\longrightarrow0
\]
is exact over **both** \(S\) and \(R\). The form parameter contributes the ordinary exact two stages \(A\xrightarrow{p\wedge}\Lambda^1_A\xrightarrow{p\wedge}\Lambda^2_A\) before \(B\). These are statements about polynomial modules, not the value of a matrix at the origin.

## Chart identities and the global proof

Off the origin choose a dual vector \(n\) with \(p(n)=1\). Write \(E=p\wedge\) on a form slot and \(I_n=\iota_n\). The identity \(E I_n+I_n E=1\) both resolves the form parameter tower and gives a potential \(I_n G\) from any closed form \(G\). It applies to both ordinary gauge curls.

Write \(E_1,E_2\) and \(I_n^{(1)},I_n^{(2)}\) for the operations on the two Riemann pairs. An algebraic Riemann tensor closed in both pairs satisfies
\[
 \mathsf R=E_1 E_2 I_n^{(1)} I_n^{(2)}\mathsf R .
\]
The contracted pair is symmetric, by pair interchange. Thus it provides a chart potential. Conversely every such symbol of a symmetric \(h\) has the algebraic and differential Bianchi identities. If \(\mathsf R(h)=0\), the identity
\[
 h-I_n^{(1)} I_n^{(2)}\mathsf R(h)
  =p\odot\left(h(n,-)-\tfrac12 p\,h(n,n)\right)
\]
gives the exact vector gauge and its unique parameter on the chart. A single ordinary spinor gradient is likewise injective away from zero.

On the punctured bases, these give an exact sequence of sheaves. Global regular sections of a trivial coefficient bundle are polynomial, by depth at the origin (eleven for \(S\) and ten for \(R\)). In particular each section of \(Z\), a subsheaf of the ambient trivial curvature bundle defined by polynomial linear equations, extends to a polynomial section satisfying the same equations. The vector and spinor gauge images on the punctured bases are trivial bundles. The \(B\) gauge image is resolved by the length-two ordinary Koszul tower on trivial bundles. All \(H^j(\mathcal O)\) for \(1\le j\le8\) vanish on either punctured base, by the same depth calculation. It follows by the cohomology sequences that \(H^1\) of the full gauge image vanishes. Thus every global closed curvature has a global polynomial potential. The chart kernel descriptions imply a polynomial vector or spinor gauge parameter by unique patching. For the form parameter one can use the exact exterior Koszul complex over \(S\); over \(R\), its cohomology sequence under multiplication by \(p^2\) puts possible new homology only in form degrees ten and eleven. This also handles the \(B\) tower globally.

In particular \(P/\operatorname{im}K_{\rm comp}\cong Z\) without momentum denominators. This does **not** give a single globally regular gauge-fixed choice of the inverse. For either base a global regular splitting on the punctured base would give a projector \(P\to P\) extending polynomially. The complementary projector has image in \(\ker F_{\rm comp}=\operatorname{im}K_{\rm comp}\) globally, by the polynomial identities. This image lies in \(\mathfrak m P\) at the origin, since every entry of \(K_{\rm comp}\) has a factor of \(p\). A direct summand \(I\subseteq\mathfrak m P\) in the local free module has \(I=\mathfrak m I\) and hence is zero by Nakayama's lemma. This contradicts the nonzero gauge rank. Thus the global construction is a quotient, not a global regular projector onto representatives, even with no covariance requirement on the projector.

## Euler reduction and base change

Ricci contraction of \(\mathsf R\) (equivalent in kernel to the Einstein contraction), divergence of \(G_4\), and the ordinary triple-gamma contraction of \(R_\psi\) are polynomial maps on \(Z\). Thus, as modules,
\[
 \ker E_{\rm pot}/\operatorname{im}K_{\rm comp}
    \simeq \ker(E_{\rm curv}|_Z).
\]
The [independent exact checks](../results/fk_eq40_20261031/physical-component-curvature-quotient-20261119/chart-checks.json) give:

| Momentum | Curvature ranks | Gauge ranks | Euler ranks | Euler quotient ranks |
|---|---|---|---|---|
| Nonnull | \(55,120,320\) | \(11,45,32\) | \(55,120,320\) | \(0,0,0\) |
| Nonzero null | \(55,120,320\) | \(11,45,32\) | \(11,36,192\) | \(44,84,128\) |

The chart identities are general, and covariance transports the Euler checks within the respective momentum classes, with a nonzero rescaling allowed for a nonnull direction. Over full \(S\) the Euler curvature kernel vanishes as a **polynomial-section module**: it vanishes at the generic point and is a submodule of a free module. Over \(R\) it is a torsion-free module of rank \(44+84\mid128\), locally free off the origin. The kernel over \(S\) followed by base change therefore does not compute the physical kernel over \(R\). Also, directly setting \(p=0\) in the curvature matrix annihilates the whole matrix, which is not a calculation of the polynomial quotient at the origin. For example \(P/\operatorname{im}K_{\rm comp}\) has 583 generators after reduction modulo the origin ideal, although its punctured rank is 495.

The [matched-source null-cone obstruction](physical-fk-frozen-null-gauge-obstruction-20261119.md) excludes supplying both ordinary target gauge arrows from the fixed typed \(H_{320}\oplus\Psi\), even over the punctured mass shell with globally regular coefficients. This is why the completed independent-component quotient cannot stand in for the missing frozen geometric \(K\), and why its Euler rank does not complete the frozen 77-column test.

The [null little-translation extension calculation](physical-fk-ordinary-null-little-extensions-20261119.md) sharpens the no-projector boundary on the physical Euler kernel. At a single nonzero null momentum, the invariant Euler potentials are already pure gauge in every sector. Thus no Lorentz-equivariant section to ordinary potential representatives exists even locally on the null orbit. Exact translation-image ranks are 10, 36 and 16; the physical curvature quotient remains well-defined.

The [sharp target base-change theorem](physical-fk-ordinary-target-base-change-20261120.md) gives exact ordinary gauge and curvature quotients at momentum depth four and surjectivity onto all Bianchi-closed curvatures at depth five. It identifies the low-depth exterior defects by Tor and reproduces the exact coordinate-axis and two-plane metric defects. The theorem is about independent target coefficients and does not fill the frozen source gauge slot.
