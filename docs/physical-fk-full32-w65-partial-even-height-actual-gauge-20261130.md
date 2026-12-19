# A partial W65 height shift descends through the actual timelike gauge

30 November 2026.

Raising all W65 auxiliary even fields gives a literal raw gauge-tail failure and an [independent odd boost obstruction](physical-fk-full32-w65-raised-even-odd-boost-obstruction-20261130.md). A partial raise instead gives a **changed polynomial timelike line with the actual old gauge and raw old arrows intact**. It puts auxiliary derivative terms into both arrows, not only into the odd-to-even return. This is not an eleven-momentum lift.

## Raise a sector disjoint from all old odd neighbors

Use the [original sealed W65 representative](physical-fk-full32-spin10-w65-uniform-line-20261129.md), before varying its embeddings among other Fock degrees. In its positive \(54_+\) multiplicity branch the old even embeddings occupy only degrees \(0,2,14,16\), and the old odd embeddings occupy only degrees \(1,15\). The latter can reach only degrees \(0,2,14,16\) under a Clifford generator. There are also old embeddings in the separate negative branches, but Clifford acts without mixing the branches.

Let \(E\) be the entire positive Fock degree 8 tensored with \(54_+\), and let \(P\) be its orthogonal projector on the even free quotient. It has dimension \(54\binom{16}{8}=694{,}980\), is real under the signed occupation complement, and is \(\operatorname{Spin}(10)\)-stable. It is orthogonal to the old even fields. For every charge \(\widehat F_a E\) lies in degrees \(7,9\) of the same positive branch and hence is in the auxiliary odd complement. In particular it is annihilated by every literal old lower \(B\) row, which is supported on old odd input coordinates.

## Exact maps and raw descent

Put \(U=I-P\) and change the even free lattice by \(D(t)=U+tP\); the odd free frame stays fixed. The effective charge arrows and formally paired kinetic are
\[
 B_a(t)=(U+tP)\widehat B_a,\qquad F_a(t)=\widehat F_a(tU+P),
 \qquad
 K_B(t)=t^2G_{U}-G_{E},\qquad K_F(t)=tG_F .
\]
Here \(G_U,G_E\) are the original orthogonal restrictions, extended by zero to the other summand. These are polynomial. They obey Clifford by localized conjugation and polynomial equality, and the displayed kinetic follows by inverse-frame pullback with the opposite-momentum formal adjoint. It equals the literal old kinetic on old coordinates and is nondegenerate on the full free quotient for \(t\ne0\).

Restore the same literal old lower rows \((C_{B,a},D_{B,a})\) and \(t(C_{F,a},D_{F,a})\) as in the uniform raw line, with upper-right blocks zero. The \(C\) rows are zero on auxiliary inputs. Because \(P\) does not touch the old even space, this keeps the exact old-to-old raw arrows. The gauge submodule is still \(tG_B^0\oplus tG_F^0\), and both raw arrows map it into itself.

Only one possibly constant term was introduced into the even residual:
\[
 C_{B,a}\widehat F_bP+C_{B,b}\widehat F_aP .
\]
It is zero term-by-term by the degree and branch support above. All other lower terms in that residual already have an explicit factor of \(t\), including the lower right block. The odd residual has a factor of \(t\) in every lower term since the entire lower \(F\) row carries one. Free-quotient residuals are zero. Thus every raw residual lies in the **actual** \(t\)-times old gauge submodule, not just the saturated coordinate tails. The same constant coordinate right inverse as on the original line gives its polynomial gauge parameters. In particular this is also a valid origin specialization, not a computation only after \(t\) is inverted.

## What this advances

For each normalized real charge, the degree-one \(B\) block restricted to auxiliary odd inputs has rank \(694{,}980\): every vector in \(E\) is \(\widehat B_a\widehat F_a\) of that vector with \(\widehat F_a E\) auxiliary. The degree-one \(F\) block restricted to auxiliary even inputs has rank \(2{,}129{,}920-694{,}980-175=1{,}434{,}765\) since \(\widehat F_a\) is invertible. Thus neither derivative disappears on auxiliary inputs. These are ranks of timelike-line coefficients, **not** ranks of their actual transverse Lorentz derivatives. This line avoids the support bottleneck of the all-even raise but has not passed a boost equation.

The raw inventory on this line is still the original one. Its [fixed Lorentz character obstruction](physical-fk-full32-lorentz-boost-gates-20261129.md) therefore still applies; a boost test must instead use a changed raw presentation such as the [minimum moving-gauge repair](physical-fk-full32-w65-minimum-moving-gauge-20261130.md). No Lorentz action of the charges, absence of extra null modes, or irreducibility is claimed.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-w65-partial-even-height-actual-gauge-exact.json) and [checker](../scripts/fk/seal_component_full32_w65_partial_height.py) verify \(205{,}920\) Fock neighbor edges and a compact exact polynomial raw-tail control. In the control, changing the safe raised degree to one that reaches the old odd rows creates 36 constant residual cells. The general descent proof is the support argument and lower-block identities above, not a dense replay.
