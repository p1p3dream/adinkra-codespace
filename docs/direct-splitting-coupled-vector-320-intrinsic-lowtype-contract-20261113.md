# Intrinsic low-type gate for the coupled four-form/vector source

**Status update, 13 November:** the generic nonnull scalar-image gate is positive, with projected rank 13 and augmented rank 14 in the complete three-form 120 block. See the [exact witness and continuation proof](direct-splitting-coupled-vector-320-nonnull-scalar-image-20261113.md). The intrinsic generic-null scalar/odd-16 lattice, gauge quotient, and physical head remain open. Prospective wording below records the pre-result contract and should be read with this update.

**14 November refinement:** [character rigidity](direct-splitting-coupled-vector-320-intrinsic-character-rigidity-20261114.md) now fixes the abstract \(\mathrm{Spin}(9)\) character of the intrinsic coupled image fibre to that of the old filtered image, because their generic images are equal. The missing calculation is the relative integral embedding, incoming odd-16 charge matrices, and null rotations, not whether a generic scalar type can disappear as an abstract summand. Later pre-result conditional language remains below for provenance.

The [complete active-Morita character size](direct-splitting-coupled-vector-320-morita-lowtype-size-20261114.md) further identifies the first integral constraint matrices: 496 target rows by 393 scalar source columns, and 2,560 target rows by 2,040 odd-16 source columns. These are finite equivariant blocks before any rank or Smith computation, not yet extracted matrices.

## The carrier to test

Work over the full polynomial momentum ring first, then over the established split generic-null DVR \(\mathcal O\) with uniformizer \(s=p^2\). Let \(U\) be the ordinary 32-odd-coordinate scalar superfield. The proposed coupled source is

\[
E=(\Lambda^4 V\otimes U)\oplus(V\otimes U),\qquad
C_{\rm mix}=\ker\bigl(T_{330}\oplus P_{320}D:E\longrightarrow W_{320}\otimes U\bigr),
\]

where the sum means the already normalized equation \(T_{330}(U_4)+P_{320}D(U_v)=0\). The flat supercharge action preserves this kernel by graded commutation with the covariant derivatives. This defines a *different source carrier* from the old scalar source and from a free vector superfield. No direct-summand claim is made.

The coupled kernel has positive **generic source rank** without a large matrix calculation. Over the momentum fraction field, \(E\) has \((330+11)2^{32}=341\cdot2^{32}\) scalar component coordinates, whereas its target has at most \(320\cdot2^{32}\). Rank-nullity gives \(\dim C_{\rm mix}\geq21\cdot2^{32}\). This says nothing about its \(L_{330}\) or \(F_{\rm hat}L_{330}\) image, its low-type scalar, or a finite gauge presentation.

Because the momentum ring is Noetherian and both displayed free modules have finite rank, \(C_{\rm mix}\) is finitely generated as a polynomial module. This existence statement supplies **no usable degree or regularity bound** for the scalar/odd-spinor image and cannot justify truncating the current fourth-order jet.

The raw component matrix is not a sensible GPU object: the source has \(341\cdot2^{32}=1,464,583,847,936\) coordinates and the projected target \(320\cdot2^{32}=1,374,389,534,720\). Even after passing to one 65,536-dimensional minimal nonnull Clifford factor, the external source has 22,347,776 coordinates. Any exact implementation of the low-type gate must use equivariant highest-weight/Morita blocks or a complete factor circuit, not a dense ambient allocation.

The abstract charge descent is also formal, not a numerical hypothesis: each flat \(D_\alpha\) anticommutes with each \(Q_\beta\), while momentum and the fixed Lorentz projectors commute with \(Q\). Thus the odd coupled equation graded-anticommutes with \(Q\), and its kernel is stable. \(L_{330}\) and \(F_{\rm hat}\) are even polynomials in the \(D_\alpha\), so their composition intertwines \(Q\). This does not bind the implementations or prove gauge descent for any eventual gauge map.

The candidate scalar/curvature image is the **intrinsic image lattice**

\[
I_{\rm mix}=\operatorname{im}\bigl(F_{\rm hat}\,L_{330}|_{C_{\rm mix}}\bigr)
\subseteq I_{\rm old}\otimes\mathcal O,
\qquad N_{\rm mix}=I_{\rm mix}/sI_{\rm mix}.
\]

This notation fixes the intended comparison map; it does **not** assert that it is nonzero, saturated, physical, or already source-constraint admissible. The full ordinary scalar image \(I_{\rm old}\) and the two-constraint image \(I_\sigma\) must not be identified with \(I_{\rm mix}\) without an exact commuting map.

The image map here is the **factor-removed** polynomial operator, not the original rank-120 preflight operator:

\[
F_{\rm hat}=660E_6-135135HA,\quad
A=\Omega_{16}(D)/256,\quad
E_6=q^2\!\prod_{m\in\{1,2,3,4,5,7,8\}}(q^2-m^2s),\quad
H=q^2(q^2-4s)(q^2-16s)(q^2-64s).
\]

The [mass-shell factor proof](adynkra-11d-scalar-120-mass-shell-factor-proof-20260913.md) establishes \(F_{120}=s^4F_{\rm hat}\). Substituting \(F_{120}\) in a null-fibre test would make every pointwise image vanish for a normalization reason and is not an obstruction. The formula fixes the abstract scalar operator; an implementation still has to bind its Fock convention to the coupled \(T_{330},L_{330}\) matrices.

There is a second normalization trap. Several archived unit-Fock target routines call the matrix \(A+660\) by the short name “Fhat.” That matrix equals the true \(F_{\rm hat}\) only **up to the nonzero \(E_6\) scalar on the \(|q|=6\) sector at \(s=1\)**. On the other charge sectors, the full \(E_6,H\) factors must be applied. The [absolute-charge scan](11d-offshell-work/P06/actual-image-curvature-fourform-selector-fhat-absolute-charge-blocks.json) finds nonzero \(A+660\) entries away from \(|q|=6\), which must not be interpreted as full-operator image. The [independent charge-six projector audit](11d-offshell-work/P06/actual-image-curvature-fourform-selector-charge6-fhat-projector-independent-audit.json) is valid on its stated sector. Any coupled low-type join must use the full polynomial \(F_{\rm hat}\), not the unfiltered unit-Fock numerator.

An [exact unit-Fock filter audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json), SHA `aace1f4df210680fbf841a19d44e4e8ca17f926acbd9cf9c8b9ea08de5210758`, checks all 3,140,062 saved PBW matrix cells against \(660E_6-135135HA=E_6(A+660)\) at \(s=1\). The full operator has 720 nonzero entries, all in \(|q|=6\); the unfiltered numerator has 800,758 nonzero entries elsewhere. A wrong unfiltered-operator mutation is detected. This binds the target operator at unit momentum, not the coupled source/target join or the intrinsic null lattice.

## Small decisive calculation

Compute, on the intrinsic \(N_{\rm mix}\) rather than its pointwise image:

1. Use the proved generic-image equality to inherit the abstract scalar `1` isotypic multiplicity, then determine the relative Smith valuation and whether any displayed scalar-positive seed represents a primitive coupled-image generator.
2. The complete incoming odd-`16` block, including both possible copies and their radical-supercharge matrices into the scalar line.
3. The nine null-rotation maps on the same low-type block.

The abstract scalar type cannot disappear from the intrinsic fibre under the now-proved generic-image equality. A proposed *physical* scalar head can still fail because the integral embedding or incoming charge maps differ. If the complete low-type block is exactly the obstructed block of the present two-constraint image, [quotient heredity](constrained-construction-next-carrier-quotient-no-go-20261031.md) prevents a later gauge quotient **of that same image** from creating a physical head. If the incoming block changes, this only opens the next tests: source conditions, explicit gauge relations, supercharge descent, and off-shell closure. A pointwise rank drop at \(s=0\) is insufficient; compare Smith valuations or an equivalent integral presentation.

Matching low-type matrices alone is a **necessary screen**, not an isomorphism of entire image modules. The quotient-heredity conclusion applies directly only after the actual image is identified with the obstructed carrier, or after the existing scalar/odd-spinor head-obstruction argument is proved to apply to the new source. Neither follows from equal characters.

## Existing evidence and missing inputs

- The [coupled scalar seed and source typing](direct-splitting-coupled-vector-320-source-typing-preflight-20261102.md) establish a nonzero projected scalar at the short jet, but do not establish a primitive \(F_{\rm hat}\) image.
- The [finite diagonal stopping order](direct-splitting-coupled-vector-320-finite-diagonal-jet-20261102.md) bounds only the chosen projected recurrence through order 15. It is not a finite presentation of all of \(C_{\rm mix}\).
- The [visibility calculation](direct-splitting-coupled-vector-320-old-constraint-visibility-20261102.md) first permits the old source constraints at orders 14 and 23 and the raw \(F_{\rm hat}\) image at order 16. Low-order projected closure therefore cannot substitute for this integral image calculation.
- The [alternative-carrier readiness audit](constrained-construction-alternative-carrier-readiness-20261031.md) distinguishes the existing on-shell physical quotient, the incomplete 320 semi-prepotential, and the obstructed two-constraint image. Their low-type conclusions must not be transferred to this mixed kernel by matching field dimensions.

**Updated implementation gate:** The exact unit-Fock three-operator join and positive generic nonnull scalar-image test are complete in the 120 highest-weight block. The next required work is a finite presentation or justified bound for the source sector affecting the `1`/`16` image, followed by the integral split-null low-type block. Do not launch a full ambient GPU kernel; use equivariant/Morita blocks.

The generic-support item is discharged for both the coupled source kernel and its scalar image. Abstract graded charge equivariance follows from the flat algebra. The finite low-type presentation and intrinsic null image lattice are not computed.

### A direct scalar-image gate before a full kernel presentation

There is a smaller exact question than finding every syzygy of the coupled source. Over the momentum fraction field \(K\), write \(\Phi=P_{320}M:E_K\to W_{320,K}\) and \(B=F_{\rm hat}L_{330}:E_K\to I_{{\rm old},K}\). For any typed scalar-image covector \(\lambda\), elementary linear algebra gives
\[
\lambda B(\ker\Phi)\ne0\quad\Longleftrightarrow\quad
\lambda B\notin\operatorname{row}_K\Phi\quad\Longleftrightarrow\quad
\operatorname{rank}_K\begin{bmatrix}\Phi\\\lambda B\end{bmatrix}>
\operatorname{rank}_K\Phi.
\]
The same test can use the unprojected auxiliary-spinor presentation, with its extra \(\chi\) column set to zero in \(B\). A single exact separating kernel vector, or an augmented-rank minor together with a certified upper bound on the rank of the coupled equation, would certify **generic scalar-image support** without first exporting all generators of \(C_{\rm mix}\). A zero result requires complete row coverage in the specified type block; selected rows cannot prove it. This is the next computational decision gate, not another projected-grade recurrence.

The field test cannot certify an intrinsic null-fibre scalar. Over the DVR, row membership can require denominators in \(s\), and a nonzero image may begin at higher valuation than the old ambient scalar's \(s^3\) leading term. Neither a zero pointwise \(F_{\rm hat}\bmod s\) nor vanishing through a few \(s\)-orders is a no-scalar theorem. If the field test is positive, the next calculation is the integral Smith/charge block for its retained scalar and both incoming odd-`16` copies. If it is negative on the **complete** scalar type, this carrier fails the scalar prerequisite and no full low-type lattice computation is needed. The image is a submodule of a free DVR target and is torsion-free, so a scalar component cannot exist only on the null fibre after its generic component vanishes.

An [exact unit-Fock charge preflight](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_charge_preflight_v1.json), SHA `5ec2cf53d404ae34927a81c720e0b20547731cb6b674a4d51c77a6b7dbc71278`, checks all 1,048,576 nonzero one-generator actions. Since each `D` shifts the saved charge by one, `L330` shifts it only by `-2,0,+2`. The full filtered `Fhat(1)` is supported at charges `±6`, so only source charges `±4,±6,±8`, comprising 3,882 of 65,536 Fock states, can affect the unit-momentum scalar readout. This is a **necessary readout-support reduction**, not a closed source-kernel truncation: other charges may still be required to cancel coupled-equation rows. The direct four-form readout uses 1,281,060 source coordinates at these charges, while the coupled four-form/vector source has 1,323,762. Neither subset is a closed coupled-kernel truncation; a complete type-block reduction remains necessary.

The same charge audit gives a safe complete unit-Fock block split: the one-`D` coupled equation takes even-charge sources to odd-charge targets and odd-charge sources to even-charge targets. Since the two-`D` scalar readout followed by the full filter kills the odd-charge source block, the generic scalar-image rank gate at unit momentum can discard that entire block without changing its answer. The retained even-charge source has 32,768 Fock states, and each odd target charge couples only its two adjacent even source charges. This nine-sector block-banded structure is a valid sparse elimination plan; dropping the even sectors outside `±4,±6,±8` is not.

For the source join, the saved coupled symbol uses the **unnormalized** gamma-traceless projection \(11v_a-\gamma_a\gamma^b v_b\), with external null polarizations scaled by two and derivative jets raised using \(C^{-1}\). Its 13-channel leading test has rank eight, kernel dimension five and \(L_{330}\) scalar rank one on that **leading symbol**. The [symbol normalization](../results/direct_splitting_fourform330_d1_20261031/null320_lowtype.json) and [joint leading receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta2_joint_leading_v2.json) fix those facts. The separate [divergence identity](../results/direct_splitting_fourform330_d1_20261031/factorization.json) concerns an unprojected spinor-32 operator, not the coupled vector-spinor-320 equation; substituting one for the other would falsely kill the desired scalar.

That leading receipt evaluates the lowering symbol on a 13-channel subspace, not the full polynomial \(D\)-matrix or its kernel. The later fourth-order forward replays likewise certify projected slices, not an effective finite presentation of \(C_{\rm mix}\). Neither may be used as the source module in a full intrinsic-image Smith computation without a completeness argument.

The [native split-to-unit Fock intertwiner](11d-offshell-work/P06/actual-image-selector-native-fock-intertwiner-proof-20261031.md) is an available target adapter, but its sign convention and source frame must be checked against this coupled source before reuse. The preceding P06 filter correction shows why a formal-to-unit adapter alone is insufficient: after transport, the full \(E_6,H\) polynomial filter still has to be applied before any image rank or selector row is interpreted.

One generator-level join is now exact: the saved charge-dual signed permutation transports the unit-Fock generators to the Cartesian source-spinor labels with anticommutator matrix \(-2C\Gamma_0\) at \(p=e_0\). The [generator-join receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_generator_join_v1.json), SHA `06ab140d90bb5b03b838f05d678263876577d6df2e569c4e1a06c3af47530640`, checks all \(32^2\) metric entries, 5,120 literal Fock anticommutators on five states, and a changed-entry mutation. This permits a consistent one-column unit-momentum canary. It does not itself join the external four-form/vector transport, the full \(T_{330}/L_{330}\) action, or the near-null DVR normalization.

## Next executable witness

Construct one **full-polynomial** source-to-target canary, not another selected projected grade: choose a four-form/vector source column with nonzero \(L_{330}\) leading symbol; evaluate the complete \(D\)-action, including momentum-raising terms, through \(T_{330}\) and \(L_{330}\) at one nonnull and one split near-null momentum; transport the scalar result through the verified native-to-unit adapter; then apply the full \(F_{\rm hat}\) filter. Require exact agreement with a separately assembled Cartesian gamma/Fock path, a changed-sign mutation, and graded \(Q\)-intertwining on the test column. This binds conventions only. A nonzero output on an unconstrained column is not evidence that \(F_{\rm hat}L_{330}(C_{\rm mix})\) is nonzero; the subsequent kernel restriction and integral low-type presentation remain separate gates.

The **unit-momentum four-form half** of this canary now passes. In an orthonormal gamma frame at \(p=e_0\), the external \((1,3,5,7)\) column and unit-Fock input state \(38632\) give a gamma-traceless projected-320 action with 176 output keys, \(L_{330}\) output on two states, and a four-state nonzero full-\(F_{\rm hat}\) image. The unprojected spinor-32 divergence equals \(2L_{330}\) on five test states. A separately coded direct Weyl-word replay reproduces the scalar output and filtered image, with a wrong-symmetry mutation. See the [primary column](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_column_join_v1.json), SHA `e946cce618f1459554ca3b2e1c4ed419d93262375e8d8bd069f9e052f26bbfba`, and [independent replay](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_column_independent_v1.json), SHA `5e866ea4fb055ee7a66b65593c335f83bc218f32e6ec38e612e221987154e188`. This is an **unconstrained** source column, not a member of \(C_{\rm mix}\); the near-null and integral-image parts of the proposed canary remain open.

The **near-null source-side half** now passes separately. For three constant-component external four-form columns at \(p(s)=v_1+s w_1\), the projected \(T_{330}\) theta-one coefficients are gamma-traceless at both powers of \(s\). The scalar \(L_{330}\) theta-two coefficients from \(G(s)^TBG(s)\) match an independent literal antisymmetric-pair expansion on 4,464 coordinates; the three columns have support patterns \([0,16,0]\), \([8,0,8]\), and \([8,0,8]\) in powers \(s^0,s^1,s^2\). A reversed \(s\)-sign changes the mixed column. See the [near-null source canary](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_source_column_v1.json), SHA `ede77597b65a824417596788d0cc314ccce8e35406ca675d0b1aed3f978f0162`. These constant-component columns are not coupled-kernel solutions, and this receipt does not apply \(F_{\rm hat}(s)\). The remaining join is the actual near-null image plus source-kernel restriction.

There is also a full **330-channel operator relation** that can replace repeated projected target assembly. Let \(u_a(A)\) be the unprojected one-\(D\), three-gamma vector-spinor map of the four-form, \(T_\alpha(A)=B_{\alpha\beta}D_\beta A\) with \(B=C\Gamma_4\), and \(P_{320}=11-\Gamma_a\Gamma^b\). The Clifford identity \(\Gamma^a u_a(A)=4T(A)\) gives
\[
P_{320}u_a(A)=11u_a(A)-4\Gamma_a T(A).
\]
Hence the coupled equation is equivalently \(11(u_a(A)+D U_{v,a})=\Gamma_a(4T(A)+\Gamma^b D U_{v,b})\), with the usual graded action on the source superfields. The [all-form check](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_gamma_trace_identity_v1.json), SHA `3d8879980572f770ed205ef4543bfbdbe3f7cca388356e790ee2b298864718e6`, verifies 330 trace identities and 3,630 projected-axis entries with a wrong-coefficient control. This is a source-map factorization, not a solution of that equation or an image/head theorem. It identifies the gamma-trace channel carrying \(L_{330}\), which the projected 320 equation does not directly constrain.

The [auxiliary-spinor presentation](direct-splitting-coupled-vector-320-aux-spinor-presentation-20261113.md) makes this equivalence exact over the polynomial and split-DVR rings: one determined odd spinor \(\chi\) replaces the projector by \(u_a(A)+D U_{v,a}-\Gamma_a\chi=0\). The \(352=320+32\) Clifford split is checked independently. On that extended kernel, the scalar satisfies \(8L_{330}=\sum_\alpha D_\alpha(11\chi_\alpha-[\Gamma^aD U_{v,a}]_\alpha)\). This is an operator-level route to the low-type calculation, not a generator bound or a physical image result.

## Exact nonnull Spin(10) block size for the scalar-image gate

The [D5 character preflight](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_block_v1.json), SHA e5909065a8524acd1bd7524f305f7f55d3446e2b1016fdb4698026c64a70ce70, reduces the first generic scalar-image question to a finite multiplicity-space matrix at the unit nonnull ray. It constructs the actual 65,536-state Fock character from the pinned five-component weights, independently reconstructs the same character as the exterior algebra of a chiral 16, and checks five full tensor-convolution replays against the factored Weyl-character calculation. The 1,920-term D5 alternant reproduces the known transverse three-form 120 with multiplicity one.

Under the Spin(10) stabilizer, the external four-form is 120 plus 210, and the vector is 1 plus 10. The gamma-traceless 320 target restricts to transverse 10 times spinor 32. On the three-form 120 isotypic component, exact multiplicities are:

| Coupled source piece | 120 copies |
| --- | ---: |
| Longitudinal vector 1 times Fock | 2 |
| Transverse vector 10 times Fock | 0 |
| Longitudinal four-form 120 times Fock | 7 |
| Transverse four-form 210 times Fock | 6 |
| **Total source** | **15** |
| **Projected target** | **14** |
| **Filtered scalar image** | **1** |

The charge-refined multiplicities make the matrix block-banded rather than merely small. Source copies by charge from -8 to +8 in steps of two are 1, 3, 2, 1, 1, 1, 2, 3, 1. Target copies by charge from -7 to +7 in steps of two are 2, 3, 1, 1, 1, 1, 3, 2. Each target block can couple only adjacent source blocks. The image row can be nonzero on at most ten of the fifteen source channels: four-form 120 channels at charges ±8 or ±4, and four-form 210 channels at ±6. The remaining five channels can still affect constraint cancellation. These are support bounds, not values of the unknown Clebsch coefficients.

Spin(10) equivariance therefore makes the complete generic-nonnull decision a 14 by 15 coupled-constraint matrix plus one 1 by 15 filtered-image row. This is a **character and matrix-size result**, not those matrix entries or their ranks. It replaces the impossible ambient dense rank with an exact Clebsch construction problem. The two longitudinal-vector copies can help cancel the 320 equation but have zero direct scalar readout because the readout uses the four-form. The next certificate must construct all 15 source intertwiners and all 14 target coordinates, bind them to the verified Fock operator conventions, and compare the augmented rank. A nonzero result still needs the integral null-DVR scalar and incoming odd-16 calculation; no off-shell claim follows from the nonnull block size.

An [exact endpoint readout](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_endpoint_readout_v1.json), SHA cc5e97587ec82608b4ff4606457ebeb2312fa6bebf6db4f6742942b51ce3ff66, now fills a small part of that image row. At each of the two extreme Fock charges, the unique Fock state is Spin(10) trivial. On the longitudinal external three-form 120, the literal four-form axis choice (0,1,2,3) gives a nonzero filtered image with 16 output keys. Independent ordered-D and Weyl-word paths agree exactly; the projected 320 source column has 176 keys in each sign. A signed eight-term combination on each extreme input maps to the unique target highest-weight line, with equal-magnitude opposite output coefficients and 34 projected-320 keys. By irreducibility of the external transverse three-form 120, the filtered readout is nonzero on both extreme-charge source intertwiners. The signed combination is eight times the null-frame coefficient-basis form (0,1,7,8); all five dual-form raising operators annihilate it, while the incorrect primal-variance action does not. It is therefore a certified highest-weight source vector in each extreme-charge 120 channel. Neither source column satisfies the coupled equation, so this does not yet establish that the image row survives on its kernel. The remaining complete 14 by 15 constraint matrix is the decision gate.

The [unit-Fock D5 action lift](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_d5_lift_v1.json), SHA bb55a146c7de656e59da547c5ac650fd2760e198f63da708b6a521b4b54376a6, supplies the missing representation action on the 65,536-state minimal factor. It transports the physical spinor generators through the sealed charge-dual permutation, constructs each Cartan and five simple-root operator as an exact quadratic Fock action, and checks all 327,680 states against the pinned Cartan weights and all 327,680 root actions against their required D5 weight shifts and charge preservation. Another 1,600 exact generator-commutator tests bind the quadratic action to the original 32 Clifford generators. The first Cartan orientation is fixed by the archived Fock weight convention. These are representation actions, not the coupled map.

This now permits two exact routes to the 14 by 15 decision. The preferred route constructs the 15 source and 14 target highest-weight lines with the pinned D5 raising action, evaluates the coupled constraint and filtered readout on those lines, and certifies the augmented rank. A fallback is a complete weight-(2,2,2,0,0) slice: direct character enumeration gives 13,789 raw source coordinates and 13,624 target coordinates in that weight. That larger slice avoids a Clebsch basis, but only a fully certified rank comparison there would decide the image question. Selected weight rows or a modular rank lower bound without a matching upper bound would not.

The [external D5 root binder](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_external_d5_roots_v1.json), SHA f88c25cb7967090ab9ce8ef6411e7e0f1487d36cd9185d781c307b4f50476626, now derives the five vector-root actions from exact gamma commutators in the same unit frame and lifts them to all 330 external four-form axes. It checks ten nonzero vector actions and 840 nonzero four-form root edges against their exact D5 weight shifts, with a sign mutation. Together with the Fock root lift, this supplies both factors needed to construct the source highest-weight kernels. It does not yet bind the dual variance of the four-form coefficient or projected target spinor, so it is not a coupled-map covariance or rank certificate.

The [target D5 covariance binder](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_target_d5_covariance_v1.json), SHA bc163e782896e0fcf6b9d8d07ade36ea346907046b424b043af3424b13b81619, closes the endpoint index-variance join. On both explicit highest-weight source columns, the 34-key projected-320 output is annihilated by all five exact simple roots and has doubled Cartan weight (2,2,2,0,0). The correct tensor action is upper-vector action in the orthonormal target frame, the physical output-spinor action, and the positive quadratic Fock action. Substituting lower-vector action is detected. This is an exact covariance check on two columns, not the complete coupled matrix; nevertheless it fixes the convention needed to construct the remaining 13 source and 14 target highest-weight lines without guessing the target dualization.
