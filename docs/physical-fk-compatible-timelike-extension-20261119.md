# Full compatible ordinary image of an auxiliary extension

19 November 2026. This concerns the changed trace-compensated source, with an optional independent symmetric metric tensor. It retains the literal extraction on the frozen \(H_{320}\oplus\Psi\) summand but changes the source and the descendant. It does not make the unchanged frozen \(F,K\) exist.

## The trace-compensated source reaches the whole compatible matter graph

Write \(p=e^0\), \(P=\Gamma^0\), let \(W,T\) denote Clifford wedge and trace in eleven dimensions, and write \(W_s,T_s\) for their ten spatial versions. Use the connection \(Z\) as the coordinate of the full 1,760-dimensional auxiliary block. The change of variables is invertible on all three Clifford bands. In the literal [trace-compensated emitter](physical-fk-combined-PBW-source-assembly-20261119.md), the source presented to the single-derivative three-form readout is
\[
 U=\left(\tfrac{25}{28}P_0+\tfrac{11}{8}P_1\right)Z ,
\]
with no trace-band contribution. The gravitino is the linear spinor-one-form part of \(C^{-1}D A_3-p\wedge Z\). Denote by \(J(Z)\) the part of this gravitino arising from \(-p\wedge Z\) alone.

The invertible spinor-one-form block \(T^2 W^2=144I+36WT\) shows that \(J\) has the same kernel as \(T^2(p\wedge Z)\). For a spatial spinor two-form,
\[
 T^2(e^0\wedge Z_s)=-2P T_s Z_s+e^0\wedge T_s^2 Z_s .
\]
As \(T_s\) is onto the spatial vector-spinor, the kernel of \(J\) is precisely arbitrary temporal \(e^0\wedge L\) plus spatial \(Z_s\) with \(T_sZ_s=0\). The rank of \(J\) is 320 per Clifford-module copy. It is the full kernel of the gauge-invariant gravitino trace \(PT-I_p\), whose output has rank 32 on the timelike chart.

The remaining issue is reaching an arbitrary **literal** three-form at fixed \(J\), including the 45 temporal components. This is necessary: changing the temporal three-form also changes its derivative contribution to the gravitino, even if the three-form curvature is unchanged.

Normalize the timelike derivatives to Hermitian Clifford generators \(q_a\). Write \(X_a=q^{\mathsf T}\Gamma_a\) for the one-derivative rows, discarding one common nonzero factor, and \(d_X=X_s\wedge\) for the spatial exterior map. The two useful subspaces of \(\ker J\) are:

1. Spatial \(B\) with \(T_sB=0\). Here \(U=(25/28)B\). The adjoint of \(d_X:\ker T_s\to\Lambda^3\mathbb C^{10}\) is the projected contraction \(\Pi_2 Y\), where \(Y\) contracts a three-form with the adjoints of the \(X_a\). Direct ordered Clifford multiplication yields
   \[
   8Y^\dagger Y-(T_sY)^\dagger(T_sY)=384I .
   \]
   Since \(\Pi_2=I-\tfrac18 W_sT_s+\tfrac1{144}W_s^2T_s^2\), this gives \(Y^\dagger\Pi_2Y\succeq48I\). The spatial three-form is surjective, with a right inverse of norm at most \(1/\sqrt{48}\) for the normalized \(d_X\).
2. Temporal \(Z=e^0\wedge L\) with \(T_sL=0\). The literal projection is \(U=[50e^0\wedge L+3WPL]/56\). Its temporal three-form part is exactly \(-d_XL\) and its spatial part is \((3/56)d_XW_sPL\).

First correct the spatial part due to \(L\) using the right inverse in item 1. In the remaining temporal readout this creates a perturbation of norm at most
\[
 \frac{3}{56}\,\frac{\sqrt{32}\sqrt{768}\sqrt8}{\sqrt{48}}
 =\frac{24}{7}.
\]
Here the temporal contraction has norm \(\sqrt{32}\), \(W_sP\) has norm \(\sqrt8\) on the traceless \(L\), and the three terms per spatial output with eight appearances per input give \(\|d_X\|\le\sqrt{768}\) on unrestricted spatial two-form spinors. The unperturbed temporal map \(d_X:\ker T_s\to\Lambda^2\mathbb C^{10}\) has smallest row singular value at least \(\sqrt{32}\) by the [earlier two-form Gram proof](physical-fk-frozen-ordinary-kernel-factorization-20261119.md). Since \(24/7<\sqrt{32}\), the effective temporal map is onto. Thus the full 165-dimensional three-form is reachable at fixed \(J\), not just its 120 curl directions.

The [exact coefficient replay](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/trace-compensated-compatible-timelike-image.json) checks all 14,400 spatial Gram entries, all 320 temporal sign and projection columns, all 1,440 spatial Clifford trace columns and the earlier two-form Gram lower bound. The norm proof is on the full minimal Clifford module and therefore does not truncate derivative action to bottom components.

For any compatible prescribed \((A_3,\psi)\), the difference \(\psi-\psi^0(A_3)\) from its fixed derivative part lies in the image of \(J\). Pick \(Z\) with that value of \(J\) and then use the exact full three-form section at fixed \(J\). In particular the *literal* matter potential image is the full compatible graph of dimension \(165+320=485\) per Clifford state. Its two ordinary gauge images have dimensions 45 and 32 and are both reachable, so the ordinary matter curvature rank is \(408\) per state. The missing 32 independent curvature directions are the trace constraint of the two-primitive-band descendant, not a gauge artifact. The proof does not claim surjectivity onto the primitive curvature outputs or transport the source inverse through the null cone.

The old metric block is independent of the new \(Z\). The old three-form and gravitino contribution obeys the same compatibility relation. Given an old metric lift, one can subtract its compatible matter output before using \(Z\). The complete ordinary curvature image is therefore the old metric image times the full compatible matter graph after conventional gauge. On the regular PBW module its generic rank is **1,988,288,708,608**, with only the previously certified metric harmonic sextic and the companion spinor trace absent from the independent ordinary target.

## A smallest metric completion within that compatible branch

An independent even symmetric traceless Lorentz tensor \(S_{ab}\), dimension 65, enters algebraically:
\[
 h'_{ab}=h_{ab}+S_{ab},\qquad A'_3=A_3,\qquad \psi'=\psi .
\]
The \(S\) component of each known gauge arrow is zero. The exact old equations \(L K=G\) and \(F K=0\) therefore still hold, including the primitive rows. The [65 exported polynomial curvature columns](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/trace-compensated-S65-metric-extension-operator.json) are the literal additional Riemann term, with all new matter rows zero.

This addition reaches every ordinary metric curvature on every nonzero momentum chart. For any literal metric, use a gradient with trace \(2p^a\xi_a\) to set the trace to zero, dividing only by a chart unit \(p_a\). Alternatively the old independent scale provides the missing literal trace of the metric directly. Its compatible matter contribution can be subtracted using the full \(Z\) matter section at nonnull momentum. The [chart and character replay](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/trace-compensated-minimum-metric-completion.json) checks all 65 algebraic columns at timelike, null and two spacelike momenta.

This is the smallest possible free Lorentz addition for this **metric** repair. The missing metric representation is the Spin(10) harmonic sextic of highest weight \(6e_1\). The first spin factor of the minimal Clifford module has first weight coordinate at most 4. Any additional field whose restricted representation has first coordinate less than 2 cannot carry the missing sextic, no matter how many nonnegative derivatives, or regular nonnull rational momentum factors, are used in an equivariant readout. The right Clifford multiplicity is common and does not affect this inequality. The exact B5 Weyl dimension check gives only the scalar, vector, spinor and two-form irreducibles below 65, all below the weight threshold. Even allowing the existing spinor two-form \(Z\) to enter the metric cannot fill it: its first coordinate is only \(3/2\).

With \(S\), the generic ordinary curvature image is the full **compatible** target, of rank \(463\cdot 2^{32}=\mathbf{1{,}988{,}569{,}858{,}048}\). The independent ordinary off-shell target still has the 32-component spinor trace deficit. Releasing that trace requires changing the two-band descendant constraint or accepting a constrained target. The extension gives a polynomial source and an exact ordinary gauge lift for this changed category; it does not establish the unchanged frozen construction, an unconstrained ordinary target, irreducibility, or a finite off-shell component action.

## Releasing the trace reaches the full independent generic target

This is a second change of category. Add one independent odd Lorentz spinor \(\sigma\) and replace only the gravitino potential:
\[
 \widetilde\psi=\psi+W\sigma .
\]
The combined source now has \(320+1+1760+65+32=2178\) components. The previous gauges have zero \(\sigma\) component. The ordinary target gauge variations and exact polynomial \(FK=0\) therefore remain unchanged.

The added spinor cannot be absorbed into the previous two primitive bands. Instead the explicit unchanged-curvature identity is
\[
 C^{-1}D G_4
   =-\tfrac14W^2(p\wedge\widetilde\psi)
     +p\wedge(U_3+W U_2)
     +\tfrac14 p\wedge W^3\sigma .
\]
The final term is a new **nonprimitive** gauge-invariant correction. It is closed identically. The independent trace is released by the exact identity
\[
 (PT-I_p)(W\sigma)=10P\sigma,\qquad P^2=p^2 I.
\]
At nonnull momentum \(P\) is invertible, so \(\sigma\) fills all 32 missing trace directions. Given arbitrary ordinary potentials, first choose \(\sigma\) to remove their trace mismatch. The remaining metric and matter then lie in the compatible target already proved onto. This gives a polynomial \(F,K\) on the **changed** source, with full generic ordinary curvature rank \(495\cdot2^{32}=\mathbf{2{,}126{,}008{,}811{,}520}\), and with all ordinary gauge arrows. Thirty-two extra free components are necessary for trace release once the previous compatible target is saturated; one spinor attains this count. This does not claim a globally minimal reconstruction from scratch.

The [32 exact column appends](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/trace-released-S32-polynomial-columns.json) give \(p\wedge W\sigma\) and the new nonprimitive descendant. The [independent checks](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/trace-released-full-generic-ordinary-extension.json) verify the trace and nonprimitive readouts on all 352 momentum-spinor coordinate columns and the polynomial Bianchi identities on 2,112 columns. At nonzero null momentum the new trace map has rank 16, not 32, so this section does not fill the independent null off-shell target. The known coupled massless lift is still available by setting \(S=\sigma=0\) in that witness. One can exclude the added spinor from the physical equation selection by the covariant local equation \(p\wedge W\sigma=0\): on a nonzero momentum chart it implies \(\sigma=0\), since \(W\sigma=p\epsilon\) would be annihilated in an orthogonal nonisotropic direction with invertible Clifford action. This is a statement about the added output, not a proof of a finite auxiliary action or off-shell closure on bottom components.

The new metric and spinor fields are not present in the frozen source, and the last term is not the frozen descendant. This result therefore cannot be used as a positive answer to the frozen six-item checklist.

### Native reproduction

The trace-released emitter preserves base columns 0 through 2080. The appended metric columns are 2081 through 2145 and the appended spinor columns are 2146 through 2177. The additional descendant is emitted in a separate `trace_nonprimitive` block. The gauge emitter keeps the existing 109 parameter columns, including the eleven source-resolution parameters.

```text
cargo run --bin adinkra-codespace -- adynkra-11d-trace-released-column PLAN F 2146
cargo run --bin adinkra-codespace -- adynkra-11d-trace-released-column PLAN K 66
```

`PLAN` is the archived `strict-A3-formal-plan.bin`. An optional last path writes the ordered derivative and momentum coefficients. The original trace-compensated command remains a separate entry point.

The [native coefficient replay](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/trace-released-native-normalized-appended-columns.json) matches all 97 appended columns and **58,705** nonzero coefficients against the independent symbolic exports. Eight gauge canaries and the original matter curvature canary are unchanged.

For the ordinary projection of the enlarged source, write \(L'\) for the three literal potentials. The conventional target complex is [exact globally at the curvature kernel](physical-fk-ordinary-component-curvature-quotient-20261119.md). Since \(L'K=G\) as polynomial operators, the enlarged source satisfies
\[
 \ker F'_{\rm ord}=\ker L' + \operatorname{im}K.
\]
Indeed any source in the ordinary curvature kernel maps to a conventional pure gauge, and subtracting its known source lift leaves zero potentials. This is an identity of polynomial modules, not a claim that the displayed \(K\) alone accounts for every invisible source variation. Localizing at generic nonnull momentum, surjectivity of \(L'\) now identifies the ordinary source quotient with the full independent conventional target modulo gauge. Neither this identity nor the rank argument treats all primitive rows as part of the ordinary quotient.
