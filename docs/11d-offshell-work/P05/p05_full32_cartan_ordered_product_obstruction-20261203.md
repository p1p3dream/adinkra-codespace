# The two isotropic charges obstruct a full opposite Ward pairing

**Result.** On the actual pinned-trait field quotient and saturated equation target, no nondegenerate opposite-momentum Ward pairing intertwines both (a=e_0) and (b=e_{15}). The compact swap proves this without computing a full operator rank. An independent literal double preimage gives (m=256, d=0), hence the ordered-product rank on the equations is 256 less than on the opposite field dual. The earlier comparison on a finite crossing sector is unaffected.

## Trait and rank comparison

Write (W_R=J^3/d_J J^2), (E_R=Pi S_{m eq}) and (D:W_R	o E_R). Use the [actual first normal](p05_full32_cartan_first_normal_naturality-20261203.md) and [saturated target](p05_full32_cartan_saturated_equation_target-20261203.md). Both modules are free over (R=mathbb Q[[delta]]); on each sign the null kernel (P) is the ordinary 256-dimensional active simple, with the null radicals acting trivially on (P). The null cokernel (C) is identified with (P) by (eta[x]=[D j/delta]), for (j) a regular lift of (x). The parity shift makes (D) even. Set (U=W/P) at null, identified with the image of (D), and (T=ab) on each module. On the regular trait (ba=kappadelta-T) and (T^2=kappadelta T), with (kappa=2) on (p=k-2deltaell) and (-2) at the opposite momentum.

Write (m=dim(Pcap T_0W)) and (d=operatorname{rank}(C	o T_0 E/T_0 U)), where the latter map applies (T_0) to a lift. The ranks are (operatorname{rank}(T_0|W)=m+operatorname{rank}(T_0|U)) and (operatorname{rank}(T_0|E)=d+operatorname{rank}(T_0|U)). A paired comparison would match the latter rank with that of the opposite field dual. Graded duality reverses the word up to a sign, and (ba=-ab) at null. The [actual opposite transport](p05_full32_cartan_opposite_isotropic_pair-20261203.md) preserves the rank: its spin map scales the two radical labels by the same nonzero scalar under pullback. It suffices to take the algebraic spin lift over a field extension, which does not change ranks.

Both defect dimensions are 0 or 256 by active simplicity and active equivariance of the even word (T). If (m=256), for each physical vector one can use (j=Tz) as its lift. Then (T(Dj/delta)=kappa D j), whose reduction vanishes on (P), so (d=0). Thus any matched comparison would require (m=d=0).

## Independent compact-swap exclusion

Let (mathcal H_T=ker T_0/operatorname{im}T_0) on the null **field quotient**, and define
[
 L[x]=[T	ilde x/delta]
 qquad (xinker T_0).
]
If (T	ilde x=delta y), then (T y=kappadelta y); thus (ymoddelta) is a cycle and (L^2=kappa L). A different lift adds (T_0 z) to the result. For a boundary (x=T_0 w) choose the lift (T	ilde w), giving (kappa T_0 w), again a boundary. These facts use the regular module, not a nilpotent model chosen at null.

With (m=0), (P) embeds in (mathcal H_T). Indeed (T_0P=0). If also (d=0), (L) preserves this embedded (P): for (j) lifting a physical (x), (D(Tj/delta)=T(Dj/delta)), and the latter modulo (delta) lies in (T_0 U). Therefore (Tj/deltamoddelta) is in (P+T_0W). The even operation (L) commutes with the active charges. On the simple (P), the two eigenspaces of (L) are invariant, so (L|_P) must be 0 or (kappa).

In the literal charge coordinates set (n_i=(1+E_i)(1-F_i)(1+E_i)) for the four compact simple roots. The checker constructs (S=(n_0n_1n_2n_3)^4) in the two spinor halves. Each (E_i,F_i) squares to zero and lies in the actual bivector span commuting with both slashes. (S) preserves the charge conjugation form, commutes with (Gamma_k,Gamma_ell) separately, and sends (e_0mapsto e_{15}), (e_{15}mapsto e_0), both with sign (+1). Its transverse action is a signed permutation. The strict compact covariance of the [actual pullback charges](p05_full32_cartan_finite_charge_equivariance-20261203.md) therefore applies over the whole trait, with (S) preserving genuine gauge and the physical kernel. No requirement that the sought pairing itself intertwine (S) is used.

Conjugation by (S) changes (T) into (ba=kappadelta-T). The null cycles and boundaries are unchanged and (S L S^{-1}=kappa-L) on (mathcal H_T). On the embedded invariant (P) this exchanges the two distinct scalar possibilities just derived. This contradiction already excludes the pairing.

## Literal value of the rank defect

There is also a direct certificate from the already bound [radical primitive tensor](p05_full32_cartan_literal_radical_class-20261203.md). Use its ideal (x=X-d_A	ilde b) and all 16 ideal primitives (g_i=w_i+R_i	ilde b-d_A	ilde c_i). In ghost degree one (pi) is the identity on coefficients; reconstruct (	ilde c) there by compact equivariance on its two (lambda)-linear bidegrees. The checker verifies all sixteen ideal restrictions and (d_A g_i=R_i x). It finds the stronger integrability identity
[
 R_i g_j+R_j g_i=0 .
]
All 136 independent symmetric components vanish at the dense gravitational point in the same equivariant tensor. Because all components were checked, equivariance gives the identity globally before fixing (a,b). Checking just two contracted labels at that one point would not suffice.

Write (	au_i) for multiplication by the radical (	heta_i), acting as signed contraction on the dual exterior masks. In these conventions ({R_i,	au_j}=delta_{ij}); both kinds of operations preserve the ideal, since it is only in (lambda). Set
[
 G_0=-	au_a g_a,qquad
 G=G_0+	au_b(-g_b-R_bG_0),qquad x'=x-d_A G.
]
The three polarized identities for (a,b) imply (R_aG=-g_a, R_bG=-g_b). Using (R_i d_A=-d_A R_i) then gives (a x'=b x'=0). In ordinary exterior coordinates (x') is independent of (	heta_a,	heta_b). Hence (z=	au_b	au_a x'=-	heta_a	heta_b x') satisfies (abz=x'). All operations preserve the coefficient ideal. The actual gauge in the pullback is (d_J(G,0)); neither a relative compensator nor an ambient gauge with inadmissible Cartan restriction is used. The checker also verifies the resulting coefficient identity (abz+d_A G=x) at the dense point.

The ordinary class of (x) is nonzero, so (m=256) by active simplicity. The regular identity then gives (d=0), fixing the rank gap, not just excluding equality. This applies to this field/gauge presentation, the saturated equation target and the stated opposite transport. It does not exclude a different complex, a degenerate pairing, or a pairing for just one charge.

[Exact receipt](p05_full32_cartan_ordered_product_obstruction-20261203.json) |
[Replay checker](../../../scripts/offshell11/p05_full32_cartan_ordered_product_obstruction.py).
