# The W65 constant arrows fail opposite-timelike normalizer transport

30 November 2026.

The [actual partial-height timelike line](physical-fk-full32-w65-partial-even-height-actual-gauge-20261130.md) admits no common opposite-momentum transport of both degree-zero arrows with its paired rest action in either sealed Lorentz field repair. This is a separate endpoint test from the [constant kinetic obstruction](physical-fk-full32-w65-partial-height-kinetic-Lorentz-obstruction-20261130.md). It uses the phases of the charge and field transport, not just the untwined \(\operatorname{Spin}(10)\) characters. The oldest literal raised-tail counterexample, the raw character defect, and the constant-return boost obstruction are collected separately in the [original three-gate report](physical-fk-full32-lorentz-boost-gates-20261129.md).

## The necessary endpoint involution

Let \(g\) be the continued boost taking \(e_0\) to \(-e_0\) and reversing one spatial direction. On real raw field and charge representations write its three matrices as \(T_B,iT_F,iT_C\), with \(T\)'s real involutions. The factor of \(i\) is required in spinorial sectors: \(g^2\) is the spin central element and conjugation sends \(g\) to \(g^{-1}\). The gauge images of the homogeneous repairs are invariant under these involutions at the opposite pair in the fixed frames. The compact group \(H_9=\operatorname{Spin}(9)\) rotating the nine untouched spatial coordinates commutes with them.

In the fixed partial-height quotient let \(P\) be the raised even projector, \(U=I-P\) and \(D=U-P\). The degree-zero arrows are \(U\widehat B_x\) and \(\widehat F_x P\). If they transport to the opposite fibre, the spinorial phases give
\[
 T_B U\widehat B_x T_F=-U\widehat B_{T_Cx},\qquad
 T_F\widehat F_x P T_B=\widehat F_{T_Cx}P .
\]
The first identity preserves \(U\), its image for any unit charge. Endpoint action covariance makes \(T_B\) an isometry of \(G_U-G_E\) and \(T_F\) an isometry of \(G_F\): the two factors of \(i\) compensate the odd sign at \(-e_0\). Hence \(T_B\) also preserves the orthogonal summand \(P\), and is an isometry of \(G_B=G_U+G_E\). Taking the signed adjoint of the second equation and adding the first gives
\[
 T_B\widehat B_xT_F=-D\widehat B_{T_Cx}.
\]
It follows that the involutions \(-D T_B,T_F\) implement the orthogonal charge involution \(T_C\) on the full Clifford carrier, including its odd arrows. Thus the degree-zero equations plus paired endpoint action suffice for this necessary test without assuming a degree-one transport separately.

## Twined quotient character

The outer reflection interchanges the two compact charge chiralities, so \(T_C\) anticommutes with the rest complex structure. In an orthonormal basis of real modes one can take \(T_C\) to fix the real part and negate the imaginary part of the \(16\) complex charge modes. Its parity-preserving Clifford implementer \(S\) is the product of the \(16\) imaginary-mode Clifford generators. It squares to one, changes exterior degree \(k\) to \(16-k\), and on middle degree is the linear Hodge star up to a common sign. It commutes with \(H_9\).

Any other implementer differs from \(S\) by an endomorphism of the Clifford multiplicity space. Compact transport makes that endomorphism an intertwiner for the outer reflection on the distinct real types \(1,10,54\). It equals their natural reflection actions up to three independent signs. The extra \(D\) on degree eight only changes one of those three signs in the twined trace, which is already tested for all choices.

Let \(z_j,z_j^{-1}\), \(1\le j\le8\), be the eigenvalues of \(h\in H_9\) in its \(16\)-dimensional real spin representation. The trace of \(Sh\) vanishes away from the middle degree, and in degree eight is, up to sign,
\[
 f(h)=\prod_{j=1}^8(z_j-z_j^{-1}).
\]
Indeed, after splitting the real spin space into eight oriented torus planes, the Hodge star pairs occupation degrees \(k\) and \(2-k\) in each plane. Only degree one in every plane contributes to the trace. The eight planar star-rotation traces multiply to the displayed product up to sign. The reflection traces on the three multiplicity types are \(1\), \(\chi_9-1\), and \(\chi_{44}-\chi_9+1\), respectively, where \(44=\operatorname{Sym}^2_0(9)\). The required quotient twining is therefore \(f\) times their signed sum over all eight sign choices.

## Exact raw comparison and gauge shortfall

The raw twined trace uses each actual Lorentz \(B_5\) representation of the repaired inventory, including the old fields. In doubled weight variables substitute \(x_1=i\) in its Weyl alternant. The \(B_5\) denominator at that point is \(2i\) times the \(B_4\) denominator times \(\prod_{j=2}^5(x_j+x_j^{-1})^2\). Exact Laurent polynomial division and \(B_4\) alternant extraction give the signed \(H_9\) multiplicities of \(T_B\) on the raw space. A vector control gives \(\chi_9-2\) as expected; the checker reconstructs each full alternating Laurent polynomial from the extracted dominant coefficients.

For either raw inventory, two coefficients already reject all signs. We use doubled \(B_4\) highest weights.

| Type | Dimension | Raw signed multiplicity | Required quotient signed multiplicity |
|---|---:|---:|---:|
| \((8,4,2,2)\) | \(54{,}675\) | \(-1\) | \(-\epsilon_{54}\) |
| \((10,2,2,2)\) | \(32{,}725\) | \(+1\) | \(-\epsilon_{54}\) |

If \(\epsilon_{54}=-1\), the first type needs signed gauge multiplicity \(-2\), requiring at least \(109{,}350\) gauge dimensions. If \(\epsilon_{54}=+1\), the second needs signed gauge multiplicity \(+2\), requiring at least \(65{,}450\). This is because raw minus quotient twining is the actual gauge twining, and the absolute signed multiplicity cannot exceed the total multiplicity. Neither case fits \(17{,}929\) or \(19{,}338\) even gauge directions.

Checking all \(B_4\) types gives the stronger required lower bounds on gauge dimension, minimized across the signs: \(398{,}929\) for the minimum repair and \(399{,}270\) for the earlier repair. They are bounds **for the given raw twined characters**, not minima over different or enlarged Lorentz raw inventories.

The result excludes the specified opposite-fibre, paired-action mechanism before a transverse boost equation or nonnull coefficient solve. It does not exclude genuinely changed quotient arrows, a different action contract, different raw fields and gauge, or a different identification of the two frames. It gives no null-spectrum result. The positive real timelike witness and actual line gauge remain valid.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-w65-opposite-normalizer-twining-exact.json) and [checker](../scripts/fk/seal_component_full32_w65_opposite_twining.py) bind both repair receipts and list all signed character checks.
