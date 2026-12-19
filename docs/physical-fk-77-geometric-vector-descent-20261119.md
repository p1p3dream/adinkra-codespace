# The sole corrected 77-column line descends through the vector-only geometric quotient

19 November 2026. This concerns the corrected fixed \(p^2D^{12}\) family with the declared scalar-preserving source gauges. The matched geometric quotient is not the full ordinary physical gauge quotient.

## The second hook

The unique candidate is
\[
A_* = 8A_1-4A_2-A_{15}+A_{16}+A_{17}-A_{18}.
\]
The actual highest \(X_5\) row was already known to factor through \(L=D\cdot\Phi\), the source scalar. The actual highest \(X_2\) row now has the same property. The replay authenticates all 13,713,726 original terms from the six corrected transcripts. Their exact combination has 630,630 terms. Eight transported target jets have 630,630 terms each. All five highest-weight identities and 48 simple-root edge checks agree exactly. The post-projector row uses target ordinals 312 through 319, derivatives \(D_0\) through \(D_7\), and \(i/8\) times the signs \(+,-,+,-,-,+,-,+\).

The unsketched division reconstructs the multiplier from the leading row:
\[
M_2=\tfrac1{20}\sum_j\iota_j (X_2 A_*)^{\mathrm{lead}}_j .
\]
It compares both Weyl bands of \(M_2 L\) against the actual operator, using sorted momentum monomials and full exterior masks. Per prime, there are 1,281,280 nonzero leading rows and 4,260,256 nonzero cubic rows. The multiplier has support 64,064; both residuals are zero. Clearing denominator 640 bounds every signed numerator by 6,563,556,679,680, below the product of the three admissible primes. Thus the identity holds in characteristic zero. Lorentz equivariance and irreducibility of each projected hook transport the vanishing on scalar-preserving variations from the actual highest covector to every coordinate.

The [independent CUDA replay](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/B5-10001-correction/actual-X2-scalar-quotient/sealed.json) verifies the same multiplier count and zero residuals in all three fields. One changed input coefficient produces 20 leading and 74 cubic nonzero residuals at each prime. Smaller controls give the same exact results under memcheck and synccheck with zero errors. The staged full verification took 0.261 s wall time on the 4090, including file and device transfers but excluding source transport and export. The matched highest frame row does **not** factor through the scalar before taking the quotient: its top exterior division has a coefficient \(-1760i/21\) at charge-normalized row zero, \(p_0^2\), and mask 4160513. Since any higher-exterior multiplier would already have an injective top exterior wedge, a lower band cannot repair this coefficient.

## The gauge lift and quotient

Use the polynomial conformal scale compensation of the [ordinary rank-76 calculation](physical-fk-direct-ordinary-null-Weyl-and-fourform-77-20261119.md#exact-generic-joint-rank-and-physical-verdict), and write \(\widetilde A_*\) for the completed frame and scale. Its metric variation on the declared scalar-preserving gauges has zero Riemann tensor. The two hook identities are independent of the scale leg. Therefore for every declared scalar-preserving shift \(G\), the polynomial operator \(\widetilde A_*G\) lies in \(\ker(\mathsf R,X_2,X_5)\). The [matched kernel theorem](physical-fk-full-null-hook-matter-obstruction-20261119.md#all-grades-and-the-global-polynomial-kernel) identifies this kernel exactly with \(\operatorname{im}K_{\mathrm{vec}}\).

One can also extend the conformal compensation directly. On the punctured momentum space \(U\), the Weyl-zero metric on \(\ker L\) has a unique conformal coefficient by the metric quotient theorem. The scalar map \(L\) has a local right section on every chart, so this coefficient extends locally to the free spinor source. Differences of local extensions are multiples of \(L\). Their coefficients are sections of the free central module \(\mathcal A\). Since \(H^1(U,\mathcal A)=0\) by depth at the momentum vertex, the local choices adjust by multiples of \(L\) to glue. Normality extends the coefficient arrays over the vertex. No inverse momentum enters the final compensation.

Normalize the vector arrow so its metric response is \(h_{ab}=p_a\alpha_b+p_b\alpha_a\). For the completed gauge variation the unique induced gauge parameter is obtained on \(p_a\ne0\) from
\[
\alpha_a=\frac{h_{aa}}{2p_a},\qquad \alpha_b=\frac{h_{ab}-p_b\alpha_a}{p_a}\quad(b\ne a).
\]
These chart expressions agree and are polynomial by normality, coefficient by coefficient in PBW order. The kernel theorem guarantees that this parameter reproduces the entire frame and scale variation, not just its metric. Conversely, such a vector-gauge lift annihilates the strict ordinary curvatures. The ordinary rank-76 result therefore makes \(A_*\) the only line in the fixed 77-column family admitting this matched geometric descent.

The descent factors globally through the scalar **modulo target vector gauge**. Let \(S=\mathbb Q(i)[p_0,\ldots,p_{10}]\), let \(\mathcal A\) be the PBW algebra, free of finite rank over \(S\), and set \(Q=\mathcal A^{321}/K_{\mathrm{vec}}\mathcal A^{11}\). The gauge arrow injects. The joint geometric curvature embeds \(Q\) in a free central module, so \(Q\) is torsion-free. The gradient formulas split the arrow at every nonzero momentum, so \(Q\) is locally free there. At the momentum vertex its length-one central free presentation gives depth at least ten. Thus \(Q\) is reflexive over \(S\).

Off the vertex, the [scalar gauge chart theorem](physical-fk-x5-fused-lowest-and-scalar-quotient-20261119.md#source-quotient-off-the-momentum-vertex) gives \(\operatorname{im}G=\ker L\) and makes \(L\) surjective. The quotient of \(\widetilde A_*\) therefore equals \(\bar M L\) there, where \(\bar M\) is a unique section of \(Q\). Reflexivity extends this section across the vertex. Choose a polynomial lift \(M\) of \(\bar M\). The difference takes values in the injective vector gauge image. Hence there exist polynomial PBW operators \(M,B\) with
\[
\widetilde A_* = M L+K_{\mathrm{vec}}B.
\]
The nonzero \(X_5\) scalar multiplier shows that the induced scalar map is not zero. The frame-row counterexample above shows why the vector quotient cannot be dropped from this assertion.

## Physical limit

This constructs an induced **vector** gauge lift for the sole bounded candidate, not the independent two-form and spinor gauges of the frozen physical target. The candidate still fails the unchanged off-shell descendant, even after rational momentum dressing, and the coupled smooth-null physical Euler check still gives zero curvature on its physical solutions. It does not yield a nonzero physical off-shell prepotential or complete the frozen checklist.
