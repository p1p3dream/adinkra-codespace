# Minimum free extension for the literal ordinary gauge tower

19 November 2026. The generic missing gauge-image rank is 77. That is not the size of a free source repair if the original two-form gauge-for-gauge tower must act exactly already on the source. For that problem the minimum is **197 new free Lorentz components**: an even three-form of dimension 165 and an odd spinor of dimension 32 give an explicit attaining extension. This changes the source and the extraction on the added fields. It does not complete the frozen physical \(F,K\).

## Category

Keep the matched free typed source \(H_{320}\oplus\Psi\) and its literal strict potential extraction on the old summand. Allow a direct sum with a finite free source in finite-dimensional Lorentz representations. All maps are Lorentz-equivariant, parity-preserving, linear polynomial operators in the central momenta and ordered PBW superderivatives, with no inverse derivatives or momentum denominators. Use \(w(D)=1,\ w(p)=2\).

The ordinary gauge parameters remain \((\xi,B,\epsilon)\), with their literal potential shifts \((p\odot\xi,p\wedge B,p\epsilon)\). In particular the source lift \(K_B\) of the two-form parameter must satisfy \(K_B(p\wedge\lambda)=0\) as a source operator, not merely after taking curvatures or projecting to ordinary potentials. No auxiliary gauge-for-gauge parameters are added. This is a condition on realization of the ordinary gauge image and its parameter tower, not on generating every potential-invisible shift of the superfield.

## The form tower forces all 165 algebraic directions

Write \(e=p\wedge\) and let \(L_h,L_A,L_\psi\) be the enlarged potential readouts. Coefficientwise dual Koszul exactness gives
\[
K_B=J e:\Lambda^2 V^*\to\Lambda^3 V^*\to M
\]
for a polynomial operator \(J\). Indeed each scalar row of \(K_B\) vanishes on \(e\Lambda^1\), so it is a row of \(e:\Lambda^2\to\Lambda^3\) followed by a polynomial row. The PBW coefficient module is free over the central ring, so the row argument applies separately to every ordered derivative term. The exact ordinary image equations now give
\[
L_A J=I+U_A e,\qquad L_h J=U_h e,\qquad L_\psi J=U_\psi e ,
\]
where the \(e\) on the right acts from \(\Lambda^3\) to \(\Lambda^4\). This is the next dual Koszul step. The same derivation works over the exact mass shell: the Koszul homology of the momentum sequence over \(S/(p^2)\) is zero in degrees two and three, by the length-one resolution of \(S/(p^2)\) over \(S\).

At operator weight zero, \((L_A)_0 J_0=I_{\Lambda^3}\). The constant \(J_0\) is equivariant: it is uniquely determined by the \(p\)-linear coefficient of \(K_B=Je\), since all \(e_a\wedge B\) span \(\Lambda^3\). The old \(H_{320}\) and \(\Psi\) contain no algebraic map to a three-form. The added source must therefore contain a full even \(\Lambda^3 V^*\) summand of dimension 165. This is in addition to the older generic rank bound, and no covariance assumption was needed for the Koszul step.

This also excludes a curvature-invisible free supplement of any size if the exact source tower is retained. The identity forces the added algebraic three-form head to produce nonzero leading \(p\wedge A_3\) on unconstrained source inputs. An addition that only moves gauge representatives cannot supply that head. In particular a free copy of the 55 two-form parameter components, shifted by \(B\) and read through \(p\wedge\), is not a lift of the unmodified tower: it changes under \(B=p\wedge\lambda\).

## The unchanged descendant is incompatible with the source tower

This stronger obstruction applies to **any** regular free PBW source, not only an extension of the old one. Compose the unchanged full-superfield identity \(C^{-1}D G_4=-\tfrac14 W^2 R_\psi\) with the factored source map \(J\). The identities above give
\[
G_4 J=e(I+U_A e),\qquad R_\psi J=eU_\psi e .
\]
At first order in the momentum ideal, the left side of the descendant is therefore \(C^{-1}D e\), while the right side is zero, since \(W\) is constant. For example, the input form \(123\) gives a nonzero \(p_0 D\) coefficient in output \(0123\). The exact charge pairing cannot erase it. The receipt checks all 42,240 nonzero first-order cells. This uses ordered PBW coefficients and no nonnull momentum inverse. It holds over the polynomial base and over the exact mass-shell quotient \(S/(p^2)\), which leaves both the needed dual Koszul steps and the first momentum grade intact.

Thus retaining the literal reducible form gauge arrow, the unrestricted free polynomial source, and the unchanged descendant is inconsistent even before imposing Euler equations. A constrained source, a changed source parameter presentation, or a corrected descendant is a different construction. This argument makes no claim about irregular sources, fixed nonzero-momentum charts, or every possible common parent.

The [auxiliary-symbol continuation](physical-fk-literal-tower-auxiliary-symbols-20261119.md) computes what any polynomial closed correction must add if the literal source tower is kept. All four Clifford bands, including both nonprimitive bands, are forced. Their individual projected curls are not separately gauge invariant.

## Why fewer than 32 further components cannot supply the spinor shift

Assume fewer than 197 components were added. After a 165-dimensional head \(J_0\Lambda^3\) is removed, the remaining modules can only be scalars and vectors. The smallest spinorial irreducible has dimension 32, and every irreducible other than scalar and vector has dimension at least 32. The exact B5 Weyl formula checks the five fundamental dimensions \(11,55,165,330,32\) and all pairs of fundamental weights. Dimension is monotone in dominant Dynkin coordinates, so no untested higher combination yields an additional representation below 32.

The weight-one gravitino map on the even three-form head is zero. The form tower identity \(L_\psi J=U_\psi e\) has no weight-one term. Its only possible weight-one term on the left is \((L_\psi)_1 J_0\): the old strict gravitino has no algebraic readout, and neither the three-form nor the remaining scalars and vectors have an algebraic map to a vector-spinor. Consequently a spinor parameter cannot pass through the three-form head into a weight-two gravitino gradient. Its lift into this even head would need at least one derivative.

The unchanged old \(H_{320}\) contribution cannot affect the desired weight-two gamma-traceless block. Its gravitino readout has no algebraic part and there is no algebraic entrance from \(\epsilon\) to \(H_{320}\). Every scalar contribution at the necessary weights is pure gamma trace, since the only first-derivative map from a scalar to a vector-spinor is Clifford injection. Opposite-parity scalars or vectors, if admitted, have no appropriate composition at this weight: parity requires an even number of \(D\)'s while the Spin center requires an odd number for a spinor-to-tensor step.

For an even vector, the first-derivative entrance from \(\epsilon\) is uniquely \(q^\mathsf{T}C\Gamma_a\epsilon\) up to scale, writing the formal derivative in fundamental spinor notation \(q\). The first-derivative exit into the gamma-traceless vector-spinor is uniquely the projection of \(V_a q\) up to scale. These multiplicities follow respectively from the single vector in \(\Sigma\otimes\Sigma\) and the decomposition \(V\otimes\Sigma=32\oplus320\). All copies of the vector therefore give multiples of the same composed operator in the gamma-traceless block. At \(p=0\) its exterior \(D^2\) part is nonzero, whereas the ordinary gradient has no such part. Its net coefficient must be zero. The target still has a nonzero gamma-traceless component, since \(\Pi_{320}(p\epsilon)\) has rank 32 at the pinned nonnull direction. Equivalently its homogeneous weight-two symbol cannot vanish after passing to the exact mass shell, which changes no linear momentum identity. This is a contradiction.

The [exact coefficient receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-gauge-tower-minimum.json) verifies all 15,872 derivative-pair and parameter input slots of the vector composition. For the chosen integer projector \(11\Pi_{320}\), the pair \((0,1)\), parameter spinor 0, and output \((0,1)\) give coefficient 11. It also binds the existing rank-32 ordinary-gradient control and tests all three exterior-square grades in the form tower.

## An attaining ordinary extension

Add independent fields \(U\in\Lambda^3 V^*\) and \(\zeta\in\Sigma\), and define
\[
h'=h,\qquad A'_3=A_3+U,\qquad \psi'=\psi+p\zeta .
\]
Keep the old vector arrow, with zero values in the added fields, and choose
\[
K'_B(B)=(0_{\rm old},\,p\wedge B,\,0),\qquad
K'_\epsilon(\epsilon)=(0_{\rm old},\,0,\,\epsilon).
\]
Then \(L'K'=K_{\rm comp}\), the form gauge-for-gauge compositions vanish identically on the source, and \(F'_{\rm ord}K'=0\). The ordinary form parameter tower is exact over the polynomial ring and its mass-shell quotient. The added spinor is pure gauge in the ordinary curvature quotient. The added three-form is not: its independent curvature is necessary for attaining the bound under this tower requirement.

The [ordered polynomial appends](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-gauge-tower-minimum-operator.json) give the literal curvature and gauge columns. The verifier composes these columns over the polynomial ring, checking both gauge-for-gauge arrows and both new curvature-gauge compositions before export.

This construction does not impose the unchanged strict descendant on the new curvature and does not release the whole independent gravitino curvature. It supplies an exact minimum for the **ordinary gauge lift in the stated changed category only**. Allowing a constrained added source or changing the parameter presentation can evade the count. The unchanged frozen source still has no literal matter lift, and an unrestricted common-parent nonexistence theorem does not follow.

The [two curvature-invisible repairs](physical-fk-frozen-pure-gauge-repairs-20261119.md) now make those alternatives explicit. A constrained rank-77 addition retains the literal source tower, while a free 87-component addition attains the exact bound with a changed source tower. Neither option adds to the original ordinary curvature image.
