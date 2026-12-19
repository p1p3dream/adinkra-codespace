# The literal form gauge requires a second central syzygy

The unchanged descendant and the literal reducible three-form gauge tower
are incompatible not only on a free PBW source, but on **every source with
a central free resolution of length at most one**. This is a necessary
condition on a constrained replacement source. It does not construct
physical off-shell \(F,K\) or exclude arbitrary constrained sources.

## The extension class

Let \(R=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(\mathfrak m=(p_0,\ldots,p_{10})\)
and \(k=R/\mathfrak m\). The ordered PBW algebra \(\mathcal D\) is free over
the central ring \(R\). Write \(E_j=p\wedge:\Lambda^j\to\Lambda^{j+1}\).
Let \(M\) be any finitely generated right \(\mathcal D\)-module with
regular readouts \(L_A,L_\psi\) into the free ordinary three-form and
gravitino potential modules. No Lorentz or derivative-degree restriction
is needed for the obstruction.

The literal two-form gauge lift is a map
\(K_B:\mathcal D\otimes\Lambda^2\to M\) with
\(K_B E_1=0,\ L_AK_B=E_2,\ L_\psi K_B=0\).
In the central Koszul complex it is a cycle in degree two: the
coefficient of the pair \(a<b\) is \(K_B(e_a\wedge e_b)\).
Precomposition by \(p\wedge\) is the Koszul differential on these
coefficients. Consequently the obstruction to writing \(K_B=JE_2\)
for a regular \(\mathcal D\)-linear map \(J\) is exactly

\[
 [K_B]\in H_2(p;M)=\operatorname{Tor}^{R}_2(k,M).
\]

Explicitly, let \(Q_3=\operatorname{coker}(E_2)\) in the central form
complex. The sequence from \(\Lambda^0\) through \(\Lambda^3\) is its
free resolution. The same class is the connecting class of the map
from \(\operatorname{im}E_2\) to \(M\) in
\(\operatorname{Ext}^1_R(Q_3,M)\). A \(\mathcal D\)-linear \(J\)
is specified freely by its values on the three-form basis, so the
central Koszul test checks precisely the required factorization.

## Why this class cannot vanish

If it did, the literal image identities would imply
\((L_AJ-I)E_2=0\) and \(L_\psi JE_2=0\). Both targets have free
ordered PBW coefficients, so the next Koszul step gives
\(L_AJ=I+U_AE_3\) and \(L_\psi J=U_\psi E_3\). After composition
with \(J\), the unchanged descendant
\[
 C^{-1}D G_4=-\tfrac14 W^2R_\psi
\]
therefore has first momentum grade \(C^{-1}DE_3\) on the left
and zero on the right. For input \(123\), output \(0123\),
charge row 17 and derivative 0, the \(p_0D_0\) coefficient is \(+1\).
Terms with two explicit momenta cannot contribute to this grade:
central momenta commute through the PBW product, and normal ordering
never decreases their order.

Thus \(\operatorname{Tor}^{R}_2(k,M)\ne0\). Equivalently, over the
regular local ring at \(\mathfrak m\), the second module of the
minimal central free resolution is nonzero. The projective
dimension is at least two and the depth is at most nine. This is a
vertex condition: the same Koszul complex contracts wherever a
momentum coordinate is invertible. A one-relation-stage constrained
ansatz cannot evade this obstruction even if it is nonfree.

On \(R/(p^2)\) the same necessity holds for the Koszul group
\(H_2(p;M)\), or equivalently \(\operatorname{Tor}^R_2(k,M)\)
viewing the source as an \(R\)-module. The free target over the
shell still has vanishing momentum Koszul homology in degree three
and the quadratic relation does not remove the first-grade witness.
This statement does not identify the projective dimension over the
hypersurface ring itself.

## The necessary resolution length is sharp

Over \(R\), the existing curvature-invisible constrained repair
adjoins \(G=\operatorname{im}E_2\) and the free rank-32 spinor
gradient module, with free PBW coefficients. In \(G\), the cycle
has the 55 first-grade generators themselves as coefficients.
Any boundary has coefficients in \(\mathfrak m G\) and thus
has momentum degree at least two. The cycle is nonzero in
\(\operatorname{Tor}_2\), and the form summand has minimal central
resolution ranks \(55,11,1\) per PBW word. The unchanged free old
source and the independent spinor gradient do not increase its
projective dimension. The repair preserves the ordinary gauge image
and the curvature descendant without producing any new curvature.
Sharpness is for the literal gauge-lift condition, not full off-shell
supergravity.

The [replay](../scripts/fk/seal_frozen_strict_tor_gauge.py) checks all
42,240 first-grade descendant coefficients and all 495 cells of
the explicit gauge cycle. The cycle closes exactly; changing one
sign makes its boundary nonzero. [Certificate and input hashes](../results/fk_eq40_20261031/physical-fk-frozen-strict-tor-gauge-20261120/).

The original free-source obstruction and the attaining constrained
repair are documented in the [literal gauge-tower minimum](physical-fk-frozen-gauge-tower-minimum-20261119.md)
and [pure-gauge repair](physical-fk-frozen-pure-gauge-repairs-20261119.md).
