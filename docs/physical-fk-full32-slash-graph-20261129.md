# Linked slash-gauge graph: nonnull quotient retained, null spectrum still fails

29 November 2026.

This is a concrete polynomial follow-up to the [unrestricted slash-selector obstruction](physical-fk-full32-exterior-tensor-dilation-20261129.md). The linked compensator avoids the previous loss of all off-shell fields at nonnull momentum. With its factorized kinetic it still has at least \(2^{39}\) null Euler modes per parity, even allowing every polynomial Noether gauge for that kinetic. No general claim about other kinetic operators or linked complexes follows.

## Maps, parameter relations, and supersymmetry

Use the globally closing exterior action \(Q_x=\delta_x(p)\) on the raw field \(V=\mathcal S\otimes H\). Use its actual inherited old gauge \(I_{\mathcal S}\otimes G_H\). Put \(q=\eta(p,p)\), \(U=\Pi(C_{\rm ch}\otimes V)\), where \(\Pi\) is parity shift, and define the even map
\[
 A:U\longrightarrow V,\qquad A(\Pi(\zeta\otimes v))=D_{\slashed p\zeta}v.
\]
Give \(U\) the parity-shifted action \(Q^U_x\Pi=-\Pi Q_x\) on the \(V\) factor. Since \(\{Q_x,D_y\}=0\), \(Q_x A=A Q_x^U\). Inherit the ordinary old gauge on each \(V\) factor through all three degrees. The graph maps on the new raw fields \(X=V\oplus U\) are
\[
 U\xrightarrow{G}\ X\xrightarrow{L}\ V,\qquad
 G u=(A u,q u),\qquad L(v,u)=q v-Au.
\]
Their composition is strictly zero, and both are even intertwiners. They are polynomial and Lorentz equivariant. This is not a polynomially split identity attachment: the second gauge block and the first readout block use \(q\), which is not a unit over the momentum polynomial ring. The \(qI\) block makes the linked map injective over the raw polynomial module. The old-gauge quotient is torsion free by the old polynomial Noether kernel equality, so \(G\) is still injective on that quotient. In raw terms a linked shift that lies entirely in inherited ordinary gauge therefore already comes from the inherited old gauge in \(U\). The remaining relations are the old gauge-for-gauge maps.

Take \(K_X=L^\dagger K_\otimes L\) with the old exterior tensor kinetic \(K_\otimes\). This is action invariant and annihilates both inherited and linked gauge directions. This choice does not replace \(L=0\) by an off-shell constraint: \(L\) is a kinetic readout. Imposing \(L=0\) as a constraint instead would make the linked quotient zero at nonnull momentum, failing before the kinetic test.

## Nonnull quotient

For \(q\ne0\), the same gauge generators have image \(\ker L\) and \(L\) is surjective. In that fibre, \((v,u)-G(u/q)=(v-Au/q,0)\); division here is only a fibre rank proof, not a definition of the polynomial gauge or kinetic. The quotient is the original exterior field module modulo inherited old gauge, so it retains the old component field copy under the previous exterior split. On this quotient the kinetic is identified with \(K_\otimes\) via \(L\), with no generic Euler modes. The construction does not assert a local old-action pullback for the enlarged kinetic.

## First failure at nonzero null momentum

The actual specialized graph generators are \(Gu=(Au,0)\), not an enlarged radical image inferred from localization away from the shell. Here \(A\) is the collective radical contraction map. Its image in the main \(V\) is exactly the radical degrees below 16, tensored with the active exterior and old field factors. The main quotient retains radical degree 16. The entire main quotient sits in \(\ker L\) at null, hence gives Euler classes for the listed gauge. After ordinary gauge it already has \(495\cdot2^{15}=16{,}220{,}160\) directions per parity, with further companion directions not needed to reject the candidate.

No larger polynomial Noether gauge for this same \(K_X\) can repair it. Modulo inherited gauge the generic kinetic has rank \(495\cdot2^{31}\) in each parity, and the graph fills its whole generic kernel. Any polynomial gauge image has rank at the null fibre at most its generic rank, also after the inherited gauge: this follows by adjoining the inherited gauge columns to the proposed generators, using the vanishing of larger polynomial minors and subtracting the constant inherited nonzero-momentum rank. Thus even after adding all polynomial Noether gauge directions, the null field quotient has dimension at least \(495\cdot2^{31}\) in each parity. But the null kinetic rank is at most the rank of its middle factor \(K_\otimes\), namely \((47+192)2^{31}=239\cdot2^{31}\) in each parity. The null Euler quotient consequently has at least
\[
 (495-239)2^{31}=2^{39}
\]
directions per parity. This bound does not rely on identifying a specialized kernel with the specialization of a polynomial kernel. It rules out the linked graph with this factorized kinetic before any old-mode matching or exact action pullback test is needed. It does not rule out a changed kinetic that does not factor through the same middle symbol or a more general linked constraint complex.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-slash-linked-graph-exact.json) binds the literal null ranks and checks both links and the rank change in a small exterior control. The full-dimensional bound is the algebraic rank argument above.

The [completed-gauge follow-up](physical-fk-full32-saturated-slash-graph-20261129.md) separates the much larger listed-gauge rank-drop bound from the constant-rank completion. The latter genuinely changes the null radical module, but any invariant kinetic on that fixed completed quotient still leaves at least 14,192,640 modes per parity.
