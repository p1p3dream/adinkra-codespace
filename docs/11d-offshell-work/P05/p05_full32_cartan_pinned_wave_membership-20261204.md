# The pinned contraction-kernel sector retains the ordinary wave

**Yes on the pinned trait.** The distinguished nonzero ordinary wave is in the null reduction of the saturated contraction-kernel image in the actual Cartan pullback. The witness uses only six genuine ideal parameters, with the sixth coefficient zero; neither relative scalar adjustment nor any pole is used. By the active-charge argument in the [rational-carrier audit](p05_full32_cartan_rational_carrier_audit-20261204.md), this sector retains all 256 ordinary waves and their simple first normals on this trait. The matched quotient sector retains none there. This does not prove generic simplicity of the smaller sector, local freeness of its extension on the full momentum base, or a kinetic.

## Literal coefficient map

Use the same signed Clifford binary as the Cartan ideal. The checker reconstructs \(C\Gamma_a\) and \(C\Gamma_{[a}\Gamma_{b]}\) and compares every entry with the archived vector and bivector constraints. The two slashes are word 1 and half of word 6, in the physical normal convention. The polynomial map sends \(e_a\wedge e_b\otimes\lambda_j\) to the product of the literal bivector quadric and \(\lambda_j\), modulo the vector quadrics. It is equivariant with the dual spin action on the linear forms. Use \(\Gamma_a^t\) for Clifford multiplication there. For the trace \(c\), gamma wedge gives \(c(\gamma\wedge v)=9v+\gamma^\#\operatorname{tr}_\gamma v\); its inverse on the two vector-spinor pieces uses the units 9 and 20. Subtracting this right inverse applied to the trace is the gamma-traceless projection.

At the cubic level the exact raw rank is 1760, with vector-relation rank 352, so the ideal rank is 1408. All 352 exact dependencies project to zero and every gamma-trace correction is in the vector-quadratic span. These checks bind the inverse from the actual polynomial ideal, not just its character. The exact contraction rank is 288 for either named null input. This last check is used for integral lifting, not as a proxy for wave membership.

## Actual wave and genuine gauge relation

Use the archived nonexact 47-coordinate wave \(X\) and its sealed Cartan primitive \(b\). Lift \(b\) by the same linear combination of the genuine archived gravitational degree-two columns. Then \(x_0=X-d_0\widetilde b\) has zero Cartan restriction and represents the physical field as \((x_0,0)\) in \(J\). The six genuine compact ideal gauge parameters \(a_j\) are the kernel of restriction on the sixteen archived count-three gravitational parameter columns, in the checker's exact ordered kernel basis. There is also one compact ideal parameter at count one. The actual scalar relative source uses \(\sigma+\delta u_s\) from the length-two attachment, not an arbitrary degree-two coefficient lift.

The physical test uses the active Clifford multiplicity and compact scalar sector. The checker spans the literal cubic ideal dual by 1,408 independent compact root words from the archived gravitational evaluation, decomposed by lambda bidegree and torus weight. Initial functional values are the archived dense-orbit values; equivariance makes application of each coefficient root on an evaluation functional identical to applying the corresponding active-multiplicity and radical-exterior generator on the value. Transposed theta actions then evaluate the literal contraction functionals in the gamma-traceless model. The complete count-three scalar row set has 8,512 raw coordinate reads, reduced by exact rational elimination to six literal independent rows of the joined array. The six count-three gauge columns alone have determinant \(616/3375\) on these rows. The separate exact substitution checker gives, in that gauge order,
\[
(c_0,c_1,c_2,c_3,c_4,c_5)=
(22145541206949888,\ 16131452861841408,\ -14978919749713920,\
 -13578709263974400,\ -46043626741432320,\ 0).
\]
The same vector fits all joined rows because the six saved rows span that entire array, including its target column. Thus
\[
 \iota_k\bigl(X-d_0\widetilde b-\textstyle\sum_j c_j d_0a_j\bigr)=0
\]
on the full tested compact scalar/active block, hence on the corresponding active simple. This is a relation on the literal ideal and genuine gauge. The counting and readout do not replace the full-cone polynomial representative by a Cartan point or by a coefficient projector on quotient fields.

For scope on possible denominators, the relative gauge equation is \(d_Ls_s=\delta^2e_s\). After eliminating a relative field, its contribution to \(\delta E_R\) is \(\delta\iota_p\widetilde f(e_s)-\delta^{-1}\iota_p d_A(\widetilde\sigma+\delta\widetilde u_s)\). The count-one ideal source likewise can contribute once at order \(-1\) in the homogeneous count-three comparison. The preliminary row screening allowed both Laurent combinations and their constant terms. The **sealed witness uses neither**: all their coefficients are zero. The integral proof below establishes membership on the true image lattice independently of any use of the screened poles.

## Integral lift in the true lattice

Over the pinned DVR define \(Y_R\subset V_R\otimes S_R^{\rm spin}\) by simultaneous vanishing of Clifford trace and contraction with \(p\). At \(k\) the combined map to two spinor copies is onto: use a vector paired nontrivially with \(k\) for the momentum coordinate, then an invertible transverse Clifford vector to adjust the trace without changing the momentum coordinate. Hence \(Y_R\) is a direct summand of rank 288 with the stated null reduction. The map \(\iota_p:I_{3,R}\to Y_R\) has the checked full rank in reduction, so it has a unit minor and an integral right inverse on this trait. The same holds after tensoring by theta.

Let \(w=x_0-\sum_j c_j d_0a_j\), an ideal coefficient vector. The checked relation gives \(\iota_p w=\delta\iota_\ell w\) (with \(\ell\) the differential's pinned opposite). The target \(Y_R\) is saturated, so \(\iota_\ell w\in Y_R\). Choose \(h\) by that integral right inverse with \(\iota_p h=\iota_\ell w\). Then \((w-\delta h,0)\in J_R^3\) and its ideal coefficient lies in \(\ker\iota_p\) **over the trait**. It gives a member of the generic image whose class is integral. Its reduction in the actual \(E_R/\delta E_R\) is the ordinary class, because the \(a_j\) have relative coordinate zero and are genuine gauge parameters. This supplies the required lift, not merely a zero read on a chosen raw null representative. Replacing the sign or scale of the normal coordinate by a unit only rescales \(h\).

[Coefficient receipt](p05_full32_cartan_pinned_contraction_map-20261204.json) · [Joined row receipt](p05_full32_cartan_pinned_wave_membership-20261204.json) · [Exact substitution receipt](p05_full32_cartan_pinned_wave_membership_audit-20261204.json) · [Membership checker](../../../scripts/offshell11/p05_full32_cartan_pinned_wave_membership.py).
