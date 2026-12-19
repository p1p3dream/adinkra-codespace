# Extreme-top radial rule: twenty nonidentity overlaps remain

**Result.** The saved 28-rotation projector reproduces both allowed finite-angle controls after genuine \(H\)-averaging. For the full residual and the specified adjoint evaluation bra, an exact orientation-reversal vanishing reduces the required sample space. Using the two already-computed moments as rows leaves twenty new finite-angle overlaps. The full projected scalar has **not** been evaluated.

## Finite-angle control and which vectors are averaged

Use the [28-node radial projector](p05_full32_metric_radial_projector-20261203.md) and the two [literal frame controls](p05_full32_nonminimal_metric_frame_contraction-20261203.md). If \(b\) is the evaluation adjoint and \(B(u)\) is the genuine global metric primitive, equivariance gives
\[
 \langle \Pi_H b,g B(u)\rangle=\langle b,B(\Pi_H gu)\rangle.
\]
The \(H\)-average on the right is the actual compact average on the metric input: each plane's diagonal becomes its average trace, and cross terms vanish. For the raw transverse \(u\), the averaged rotation is \(2z\eta+(1-11z/18)u\), where \(z=\sin^2\theta_1+\sin^2\theta_2\) from the saved vector half-angle tangents. This is not equivalent to using an unaveraged point functional on the rotated spinor cochain. The checker evaluates that invariant contraction at all 28 angles and sums the saved exact rational weights. It returns the unrotated reads \(4481\) and \(48138\) for the trace and raw transverse controls as exact rational equalities in the chosen numerator residues. Multiplication by their independently bound finite-comparison normalizations commutes with the test. Both positive controls therefore behave as allowed types at finite angle, not merely at the derivative at identity.

## Orientation reversal of the actual adjoint overlap

Now use the actual full \(s=D^*r\) and the averaged \(b\), with no claim that either is a pure allowed isotype. Both lie in \(\lambda_{\rm act}^3\theta_{\rm rad}^6\theta_{\rm act}^2\) with the same active spinor argument in the spectator. The full residual is compact invariant. Compact averaging of the bra preserves all the half counts, so this description remains true for \(\Pi_H b\).

At the compact rotation \((\theta_1,\theta_2)=(\pi,0)\), the spin lift \(i\Gamma_0\Gamma_2\) is off-diagonal in the archived radical/active split, verified from the literal matrices. It interchanges the two orthogonal halves. Consequently the overlap is zero at this orientation reversal. More strongly, in a Taylor expansion at this frame at least four slots from the three active lambdas and the active spectator must use a same-half entry, all of which vanish to first order there. In the exterior factor the rotated radical count at the base is two instead of six. Any nonzero determinant term against the original theta half pattern must use at least four more same-half entries. Thus every monomial term contributing to the overlap has total angular order at least eight. This bound survives summing coefficients and averaging the bra; no nonidentity point evaluation is presumed spherical.

## Reduced exact sample rule

Write \(u=\cos^2\theta_1+\cos^2\theta_2\), \(v=\cos\theta_1\cos\theta_2\) and set \(p=1+v,\ q=u+2v\). At \((\pi,0)\), the leading terms of \(p\) and \(q\) are nonzero multiples of \(\delta_1^2+\delta_2^2\) and \((\delta_1^2-\delta_2^2)^2\), respectively. At each fixed weighted degree, the corresponding leading monomials are linearly independent: after dividing by a power of \(\delta_1^2+\delta_2^2\), they are distinct powers of \((\delta_1^2-\delta_2^2)^2/(\delta_1^2+\delta_2^2)^2\). The degree-six radial enclosure therefore restricts the overlap to the 22 monomials
\[
 p^i q^j,\qquad i+j\le6,\quad i+2j\ge4.
\]
The removed six coefficients cannot be canceled by other terms at their lowest angular order.

At identity, \(p=2,q=4\) and the angular Casimir read on this polynomial is \(18\partial_p+72\partial_q\) there, from the radial operator. The [receipt](p05_full32_nonminimal_metric_extreme_radial-20261203.json) uses the already-known identity and Casimir moments as the first two interpolation observations. It selects twenty of the saved nonidentity angles, then certifies the replacement rational projector rule on every one of the 22 monomials. The known two moments contribute \(5600\bmod 65521\) to this particular rule in the finite-comparison normalization. This is only a partial sum; the remaining twenty genuine averages of the rotated full residual are required. The next computational step is the actual spin-circuit contraction with the longitudinal angle and the ordered orthonormal transverse two-frame averaged, not an increased sparse cap. No image or dual conclusion follows.

Checker: p05_full32_nonminimal_metric_extreme_radial.py.
