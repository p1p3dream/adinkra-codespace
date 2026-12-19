# The Cartan ideal carries the ordinary first-normal response

Let A denote the minimal gravitational polynomial complex, B its Cartan restriction, and I the coefficientwise kernel. The quotient map commutes with the entire family of differentials at p = k + δℓ, not merely with the differential at k. All three coefficient modules are constant in δ. Consequently the first-normal map β, given by the induced action of the derivative of the differential, is natural for both inclusion and quotient.

The [rank-six certificate](p05_full32_cartan_boundary_minor-20261203.md) says H³(A) maps to zero in H³(B) at the selected nonzero null momentum. The [physical first-normal isomorphism](p05_full32_pure_spinor_full_first_normal_transport-20261203.md) identifies all of H⁴(A) as β_A H³(A). Thus H⁴(A) also maps to zero in H⁴(B): for each field class x, restriction of β_A x equals β_B of the restriction of x, which vanishes.

**Consequence for the smaller candidate.** Write i for inclusion of I. For any x in H³(A), exactness gives a lift y in H³(I), and i_* β_I y = β_A x. Hence the ordinary 256-dimensional field-to-equation response is recovered after inclusion from I. More precisely β_I induces an isomorphism from H³(I)/ker i_* to H⁴(I)/ker i_* at k. This does not assume a choice of splitting, uniqueness of lifts, or that β_I itself is injective. It supplies neither an action on I nor an exclusion of additional modes.

**Tests still needed.** In the compact physical multiplicity, H²(B) controls extra field lifts via the connecting map, modulo the image of H²(A). Extra equation lifts are measured instead by coker[H³(A) → H³(B)], in the potentially different radical-count sector of the equation. On the chosen trait, the derivative multiplies by λ CΓ(ℓ) θ, involving two radical variables in the k frame, so a count-three physical field goes to count five. Do not use the rank-six count-three calculation as acyclicity in count five or in all compact types. No new matrix rank is used in the argument above.

## A section on equation cohomology for the chosen normal

The [degree-one certificate](p05_full32_cartan_ghost_one_minor-20261203.md) now makes the field inclusion i₃ an isomorphism in the physical count-three multiplicity. The [count-five receipt](p05_full32_cartan_count5_cohomology-20261203.json) finds one Cartan H³ line there: 22 − 15 − 6 = 1. By the connecting sequence that line is precisely the kernel of the equation inclusion i₄ in the count-five scalar multiplicity. The other line maps onto the ordinary equation line.

There is a distinguished way to separate the two at this fixed null momentum and chosen normal. For an ordinary equation class e, put
[
s(e)=β_I\,i₃^{-1}\,β_A^{-1}(e).
]
The derivative uses only radical variables in the k-frame, so it respects the active charges (in the graded sense), commutes with the compact stabilizer of the frame, and raises the count by two. Naturality gives i₄ s(e) = e. Consequently s i₄ is an idempotent on this **equation cohomology sector**: its image is the ordinary response and its kernel the extra connecting line. No inner product or arbitrary choice of representatives enters. This is not a local polynomial projector on fields, a splitting over all momenta, or a statement about the radical charges on either line.
