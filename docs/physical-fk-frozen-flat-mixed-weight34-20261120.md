# The first mixed momentum/PBW strict-flat channel

The [complete momentum-cutoff-two theorem](physical-fk-frozen-flat-complete-momentum-cutoff-two-20261120.md) supersedes the remaining-window statements in this note. All solutions through that cutoff are homogeneous quadratic.

20 November 2026. For three-form potentials of momentum degree at most two on the reduced polynomial null shell, the homogeneous momentum result does not by itself rule out cancellation between momentum degrees one and two. The **weight-34** calculation below excludes the new linear top-volume term. It certifies the exact target and the frozen image at weights 34 through 36. A bundle bound confines any remaining mixed correction to weights 24 through 33.

The weight used here is \(w=g+2d\), with exterior PBW degree \(g\) and momentum degree \(d\). The Weyl derivative raises \(w\) by one: its wedge raises \(g\), while its contraction lowers \(g\) and inserts one momentum. Ordinary momentum wedge raises \(w\) by two. The literal flatness equations thus separate this weight even when they do not separate momentum degree. A constant three-form potential cannot be closed for every null \(p\): the null vectors span \(V\), and exterior multiplication by every vector detects a nonzero three-form. There is no degree-zero term.

## Lower edge of a possible mixed correction

Write \(A=A_1+A_2\) in momentum degrees one and two. The coefficient of the highest ray power in the [literal null equations](physical-fk-frozen-flat-homogeneous-quadratic-20261120.md#why-mixed-exterior-grades-cannot-add-a-target) is the active contraction of the longitudinal part of \(A_2\). It must vanish on its own. The radical condition also separates by momentum degree. Hence the longitudinal part of \(A_2\) lies in the top radical determinant line, and the previous line argument makes it zero. In particular, \(A_2=p\wedge\iota_p B_2\) for a constant donor \(B_2\), whether or not the two-degree sum is homogeneous.

For a PBW grade \(g<16\), no longitudinal coefficient of \(A_1\) can carry all 16 radical directions. For \(g\geq16\), the radical condition puts \(\iota_p A_1\) in the subbundle
\[
\Lambda^2 V\otimes\det R\otimes\Lambda^{g-16}(S/R)
   \ \subseteq\ \Lambda^2 V\otimes\Lambda^g S .
\]
The inclusion wedges the top radical line with exterior lifts from the quotient, so it is independent of those lifts. On each projective null line, \(\det R\simeq\mathcal O(-8)\) and \(S/R\simeq R(1)\) embeds into the trivial spinor space twisted by \(\mathcal O(1)\). The degree-two polynomial \(\iota_p A_1\) therefore takes values in a bundle embedded in a sum of \(\mathcal O(g-22)\) line bundles. It vanishes on every such line for \(g\leq21\). A tangential closed linear \(A_1\) is zero by the polynomial Koszul identity. Consequently no linear term, and no quadratic homogeneous term, survives at weights at most 23.

## Weight 34: a two-row characteristic-zero obstruction

At weight 34 only \((g,d)=(32,1)\) and \((30,2)\) occur. A closed degree-one top-volume term is \(A_1=(p\wedge B)\Omega_{32}\) for a constant \(B\in\Lambda^2 V\), with irreducible dimension 55. This is injective as a map into polynomial outputs. Indeed, if the linear closure equation holds modulo \(p^2\), its quadratic residual is \(p^2\) times a constant four-form. Wedging once more makes that constant four-form vanish, so the ordinary polynomial exterior Koszul identity applies. If any linear term were in the image of the flat target, complete reducibility over characteristic zero would give a covariant section over this whole irrep.

The quadratic term is tangential by the highest-power argument. Its constant donor space is \(\Lambda^3 V\otimes\Lambda^2 S\), with exactly **one** copy of \(\Lambda^2 V\) by the independently computed character inventory. A nonzero representative is obtained by applying the infinitesimal two-form action \(L_B\) to the exterior-form factor in the Clifford three-form tensor:
\[
B_2(B)=\sum_{a<b<c}\eta_{aa}\eta_{bb}\eta_{cc}\,
     L_B(e^a\wedge e^b\wedge e^c)\otimes(\Gamma_a\Gamma_b\Gamma_c C).
\]
The fixed spin pairing \(C\) is bound to the literal bracket by \(\Gamma_aC\). The exact replay verifies all 605 vector/spin infinitesimal covariance checks and uses invariant spin volume to turn two alternating slots into PBW degree 30. Thus any covariant continuation is a scalar multiple of \(p\wedge\iota_p B_2(B)\).

At the pinned null \(p=(1,1,0,\ldots,0)\), take \(B=e^0\wedge e^2\). In the literal Rarita curl, after stripping the common Weyl contraction factor from the first column, the two selected rows of the linear and quadratic responses are
\[
\begin{pmatrix}
-48&-720\\
12&120
\end{pmatrix},
\qquad \det=2880.
\]
The replay also checks the exterior closure of both terms and the exact zero separately of the top wedge and the tangential quadratic contraction. No relative coefficient cancels these two rows. A single failing momentum suffices to exclude a polynomial identity for the unique possible intertwiner; this is not an inference from favorable samples. Hence the linear term cannot occur in any weight-34 strict-flat solution, covariant or not.

The resulting weight-34 target is exactly the [31,461-dimensional homogeneous PBW30 quadratic target](physical-fk-frozen-flat30-quadratic-complete-exact-20261120.md), with its entire frozen lift. Weights 35 and 36 have no possible linear term at all, so are already complete with dimensions 3,552 and 165. The only possible correction from mixing momentum degrees at this cutoff is in weights **24 through 33**. This theorem does not classify that remaining window or construct a regular off-shell \(K\).

[Exact all-55 donor replay and minor](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-homogeneous-quadratic-20261120/mixed-top-quadratic-obstruction.json).

## Exact multiplicity bounds in the remaining window

Each leading linear irrep needs a tangential quadratic responding copy. The response map loses precisely the homogeneous quadratic kernel copies already classified, so the leading multiplicity is bounded above by the smaller of the linear multiplicity and the remaining quadratic multiplicity. The [exact character inventory](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-homogeneous-quadratic-20261120/mixed-window-inventory.json) excludes the full 703,494-dimensional doubled-weight \((10,10,0,0,0)\) in each of weights 24 and 26. It also excludes one adjoint copy each at weights 26, 28 and 30. These are exclusions by missing channels, not a full kernel calculation.
