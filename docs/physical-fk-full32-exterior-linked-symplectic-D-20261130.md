# A completed linked symplectic gauge preserves the nonnull exterior module but fails at null

30 November 2026.

A new linked polynomial complex retains the **entire** original nonnull exterior quotient while replacing its null radical module. The explicit polynomial relations remove the rank jump of the incomplete graph, without adding gauge only at the fibre. The new null module still fails: any paired Ward kinetic has at least \(23{,}178{,}608{,}640\) null Euler modes per parity. This rules out one active physical simple for this complex before an old-action coefficient search.

## The maps and actual parameter relations

Use the closing exterior field \(V=\Lambda C_{\rm ch}^{\vee}\otimes H\) and retain the actual ordinary tensor gauge in every copy. Write \(q=p^2\) and take the [symplectic quadratic](physical-fk-full32-exterior-symplectic-D-gauge-20261130.md)
\[
 L=\tfrac12(C^{-1})_{ab}D_{e_a}D_{e_b}.
\]
It is even, real, Lorentz-polynomial, commutes with all supercharges, and preserves inherited ordinary gauge. Let \(Z\) be the determinantal kernel map of \(L\) on the exterior factor, tensored with the identity on \(H\). For clarity, if \(r\) is the generic rank of \(L\) on the exterior factor \(S\), define its polynomial columns invariantly by
\[
 Z(\alpha\otimes u_0\wedge\cdots\wedge u_r)
  =\sum_{j=0}^r(-1)^j
    \alpha(Lu_0\wedge\cdots\wedge\widehat{Lu_j}\wedge\cdots\wedge Lu_r)\,u_j,
 \qquad \alpha\in\Lambda^r S^\vee .
\]
Here the parameter tensors are assigned their induced field parity. Applying \(L\) gives zero because \(\Lambda^{r+1}L=0\) as a polynomial matrix. In a chart with a unit \(r\)-minor the corresponding columns span \(\ker L\), including on specialization. The rank of \(L\) is constant on the punctured null shell and at nonnull momentum, so those charts cover every point under consideration. No minors of product-sized coordinates need to be assembled for the proof. The construction is natural for transformations commuting with \(L\); differentiating that naturality for the charge action gives \(Q\)-stability of \(\operatorname{im}Z\) with polynomial parameter operators.

The changed raw field is \(V\oplus V\), with actual linked gauge and readout
\[
 G(w,\eta)=(Lw,-q^8w+Z\eta),\qquad H_{\rm link}(v,u)=q^8v+Lu .
\]
Both maps are polynomial and \(H_{\rm link}G=0\); the exact relations among the new gauge parameters modulo inherited gauge are \(Lw=0\) and \(Z\eta=q^8w\). Locally, write \(w=Z\xi\); the remaining relation is \(\eta=q^8\xi+\eta_0\), \(Z\eta_0=0\), with the local kernel of \(Z\) split by its unit minor. The ordinary metric, three-form and spinor gauge towers are inherited. These are actual gauge generators and relations, not a prescribed null gauge saturation. The two nonunit blocks in the readout drop rank at nonzero null momentum, so the displayed link is not an identity attachment to the original readout.

On each nonzero momentum chart the module image of \(L\) is a direct summand over the local polynomial ring by constant rank. Therefore \(q^8v+Lu=0\) implies \(v\in\operatorname{im}L\): reduce modulo that direct summand, where multiplication by \(q^8\) is injective. Write \(v=Lw\) and \(u=-q^8w+Z\eta\). This identifies the local polynomial kernel of the readout with the actual completed gauge, not with the generally larger pointwise kernel at null.

## Nonnull retention and the actual null quotient

At \(q\ne0\), the readout is onto, and its pointwise kernel is exactly the gauge. Thus the whole original exterior quotient remains, including the ordinary old off-shell field copy in the original exterior split of the readout. The polynomial action \(H_{\rm link}^\dagger K_\otimes H_{\rm link}\) descends and has no nonnull Euler modes, because the original tensor kinetic is nonsingular on that nonnull quotient. This gives a nonnull retention test, not a globally polynomial identification of the exact old kinetic block.

At nonzero null momentum the **same** actual gauge columns have image
\[
 \operatorname{im}L_0\ \oplus\ \ker L_0
\]
in the two fields modulo inherited gauge. The quotient therefore has the following exact null \(Q\)-module, using \(L_0\) to identify the second quotient:
\[
 X_{\rm null}=(V_0/\operatorname{im}L_0)\ \oplus\ \operatorname{im}L_0 ,
\]
where \(V_0\) here is already modulo inherited gauge. Each parity has \(208{,}753{,}459{,}200+854{,}250{,}946{,}560=1{,}063{,}004{,}405{,}760\) field directions, exactly the nonnull quotient dimension. Omitting the determinantal columns would instead lose \(208{,}753{,}459{,}200\) gauge directions per parity at specialization and fail even this rank test. The completed gauge passes, although the pointwise readout still has smaller rank at null. The pointwise output image is not the specialized field quotient.

## The first remaining failure

Use the Boolean paired-slot model of the scalar \(L\) gauge. After active matrix extraction, the two summands above are \(B/(\ell)\) and \(\ell B\), each with \(m=126{,}720\) active multiplicity generators before the Boolean factors. Here \(B=\mathbb C[x_1,\ldots,x_{16}]/(x_i^2)\) and \(\ell=\sum_i x_i\). The radical charges act as multiplication by \(x_i\) times an invertible matrix on the generating space, as follows from \(L_i=-D_{e_i}D_{f_i}\) and \(Q_{f_i}=D_{f_i}\) at null.

The principal ideal has top and socle each of dimension \(m\). Its top is generated by \(\ell\), and its socle is the last Boolean monomial, which belongs to \(\ell B\). The quotient has radical top of dimension \(m\) and socle of dimension at least \(1{,}430m\) by its last nonzero Boolean degree. The whole null multiplicity module therefore has top \(2m=253{,}440\) and socle at least \(1{,}431m=181{,}336{,}320\). It is not the original free radical module.

The opposite Ward dual has socle of dimension \(2m\), the top dimension of the opposite field quotient. An intertwining kinetic must take the source socle into that socle. Its reduced kernel is therefore at least \(1{,}429m\). Restoring the active matrix factor and pairing the two parities by an invertible active charge gives at least \(128\cdot1{,}429m=23{,}178{,}608{,}640\) Euler modes per parity. This is an obstruction for the actual completed complex, not a failure of a particular kinetic ansatz. No one-simple kernel or old physical mode match follows, and a kinetic search on this complex cannot repair it.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-exterior-linked-symplectic-D-exact.json) and [checker](../scripts/fk/seal_component_full32_symplectic_D_linked.py) verify the link, determinantal relations, completed ranks, and Boolean ideal control in small exact matrices. The full-size results use the factorized module argument.
