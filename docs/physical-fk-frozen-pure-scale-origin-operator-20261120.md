# A genuine origin operator in the unrestricted scale block

20 November 2026. The fixed corrected 77-column test with an arbitrary independent scale and **both PBW parities allowed** has a nonzero curvature operator on a square-zero origin quotient. It has zero frame. Its matter curvature survives for the operator itself, not just after choosing a preferred source input. The top-exterior branch of these scale multipliers has rank **3,840** for a nonnull direction and **3,824** for a null direction. These are ranks in operator coefficient space, not numbers of propagating polarizations.

## The actual operator and the equations it passes

Use \(B=\mathbf Q(i)[t]/(t^2)\) and \(p=t n\) for a fixed covector \(n\). This is supported only at the origin, even when \(n\) is nonnull. Set all frame coefficients to zero. Let \(T\) be a constant Weyl exterior word of degree 29 and take
\[
 B_{\rm scale}(\Phi)=T\,L(\Phi),\qquad L(\Phi)=\sum_aD_a\Phi_a .
\]
This is an allowed row of the unrestricted scale comparison. The [literal polynomial source gauge identity](physical-fk-scalar-source-origin-20261119.md) gives \(L G_2=L G_5=0\) over this quotient. Thus the scale row vanishes on every declared scalar-preserving source gauge input.

The metric of this row is conformal, and its Riemann and Einstein outputs have two momentum factors and are zero. The scalar part of the [strict three-form plan](physical-fk-dual-typed-strict-potentials-20261119.md) is quadratic in the charges. In \(G_4\) the exterior term has degree \(2+29+1=32\); there is already one factor \(t\) from the curl. Every contraction adds another factor of \(t\) and vanishes. The strict derived gravitino has one more derivative, so its ordinary curl would require exterior degree 33 and is zero. Therefore
\[
 \mathsf R=R_\psi=0,\qquad G_4=t\,(\text{top exterior word})\times
                 (\text{constant four-form row}).
\]
Since \(D_\alpha G_4=0\) and \(tG_4=0\), the unchanged descendant, Bianchi and Maxwell equations hold. The gauge-invariant metric derivative selector holds as well: its Riemann response to the gravitino has two momentum factors. These are identities of all coefficient rows, not only on one source input. This test does not impose the stronger uncurled potential relations.

For \(n=e^0\), take \(T\) with mask **0xfffffff8**, in the pinned descending leading word order. The exact operator includes
\[
 (G_4)_{0123}\big|_{\Phi_2}=-15840\,i\,t\,D_{\mathrm{top}},
\]
where \(D_{\mathrm{top}}\) is the descending exterior volume. The coefficient uses the literal scale plan with its \(i/2\) normalization. A null-direction witness also exists: for \(n=e^0+e^1\), the mask **0xfffefffc** has a nonzero projected four-form coefficient on input spinor 1. An ordinary component gauge cannot change either curl, since gauge-curl composition is zero over every coefficient base.

## All degree-29 scalar multipliers in this construction

For each four-form chart row and source spinor \(s\), the top coefficient is linear in the 29-element word. The two charge labels of the scale potential and the final source charge \(s\) must be its three-label complement. This gives a 3,840-by-4,960 integer matrix after clearing the common factor \(i/2\).

The replay expands all 2,640 exterior-degree-two words of the literal scale plan and matches an independent plan reader. The signed gamma shifts partition the top synthesis into 32 disjoint xor sectors of 120 rows each. On the nonnull chart every sector has full row rank at both 257 and 509, hence exact rank 120. On the null chart the first sixteen sectors have rank 120 and the other sixteen rank 119. Rational elimination reproduces each deficient rank. Thus the exact images have ranks \(3,840\) and \(3,824\), respectively. Covariance transports them within the two effective direction classes. The null cokernel is one 16-dimensional Spin(9) spinor: it has the odd spin-centre character of the four-form times input spinor, and the smallest irreducible with that character is the 16.

## Parity and scope

The multiplier \(T\) has odd exterior degree. Thus this is not a parity-preserving scalar multiplier. In fact on a **nonnull first-order direction** no even scalar multiplier of the form \(T L\) can give pure-scale physical curvature. The ordinary Rarita Euler contraction is injective on closed Rarita curls at the effective nonnull direction, so \(R_\psi=0\). The unchanged descendant then makes \(G_4\) annihilated by every charge. On the \(t\)-coefficients the charges act by exterior insertion, so \(G_4\) must lie in degree 32. But an even \(T\), followed by the odd \(L\) and quadratic scale potential, yields odd PBW curvature. It must be zero. This does not classify the parity-preserving null direction.

The example does not contradict the global theorem over polynomial powers \(S/(q^n)\). Here \(q=0\), but the square-zero origin quotient is a further nonflat base change, and the operator kernel does not commute with that change. Nor does the example construct an off-shell extension, a new target gauge arrow, or a propagating multiplet.

[Coefficient replay](../scripts/fk/verify_frozen_pure_scale_origin_operator.py) and [exact rank receipt](../results/fk_eq40_20261031/physical-fk-frozen-pure-scale-origin-operator-20261120/sealed.json).

The [origin scale boundary theorem](physical-fk-corrected-77-origin-scale-boundaries-20261120.md) rules out all square-zero curvature survivors in the fixed family if the scale is Lorentz-covariant, or independently if the first uncurled metric law is imposed. The unrestricted odd scale witness fails that uncurled law at momentum zero. For pure scale the uncurled exclusion also holds on every uniform origin jet with Einstein imposed.
