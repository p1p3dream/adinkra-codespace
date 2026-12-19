# The quadratic degree-31 spinor lifts on the full null shell

The unchanged frozen frame has a polynomial lift for the full
**32-dimensional quadratic spinor family** in PBW degree 31. The
corrected witness satisfies **all 20,416 literal rows** in characteristic
zero: 9,544 three-form and 10,872 metric quotient rows. No scalar input
is needed. This result supersedes the earlier spinor exclusion and does
not establish that the entire strict flat gauge image is complete.

## Target

Let `S` be the 32-dimensional spin representation with invariant
alternating pairing and volume `Ω`. Use
`Λ³¹ S = S* ⊗ det(S)`. For a constant spinor `χ`, form a two-form
with spin coefficient `Γ(p) Γ₂ χ` and use the spin pairing and
`Ω` to convert it to a PBW degree-31 coefficient. Exterior
multiplication by `p` in the vector slots yields the three-form.
Here `Γ₂` is antisymmetrized Clifford multiplication in the dual
two-form slots. The construction is polynomial, equivariant, and
quadratic in `p`.

On the reduced shell, the radical spin derivatives annihilate the
coefficients because `Γ(p)²=0` and `Γ(p)` is skew-adjoint for the
spin pairing. The Clifford anticommutator gives
`(ι_p Γ₂)(v) = Γ(p)Γ(v) - (p·v)`. After the extra `Γ(p)`,
the first term vanishes and the second dies after multiplication by
`p∧` in the vector slots. Thus `p∧A=ι_p A=0` with full radical
support. The strict null equations give zero ordinary four-form
and derived gravitino curls.

This is the **entire** quadratic PBW degree-31 sector with full
radical support and `p∧A=ι_p A=0`. The polynomial Koszul argument
for the [top-volume target](physical-fk-frozen-flat-top-volume-gauge-20261119.md)
applies to each spinor coefficient: a quadratic target is
`p ∧ ι_p B` for a constant spinor-valued three-form `B`.
The donor decomposes into irreducibles of dimensions
32, 320, 1,408 and 3,520. For the final three, an exact null
evaluation detects a nonzero radical residual on a highest vector.
The 32-dimensional Clifford three-form copy has zero residual by
the anticommutator above. This classification does not include
targets with fewer radical factors.

## Convention correction and exact lift

The geometric target above is written in exterior powers of the
vector representation; the literal bank outputs a covariant
three-form. Lowering the indices contributes a minus sign to the
Cartan components containing the time axis. The old two-row check
used `8 + 2·4`. The correct target is `8 + 2·(-4) = 0`, so
that source row relation is satisfied. A separate calculation
transported the known top-volume source through 36 transverse
two-form directions and multiplied on the right by the appropriate
charge. Its first-momentum target has precisely the corrected
relative signs modulo 257 and vanishes in every lower or metric
row. That control uses a different source construction from the
quadratic witness.

The finite leading source basis has 25 covariants. Five of its
frame columns suffice for the full lift; their exact coefficients
and row residuals are in the receipt. Both embeddings at each
split prime were evaluated on the RTX 4090 and combined under the
strict integer numerator bound. An independent 257 replay verifies
the recovered literal matrix. Metric substitution and final
residuals use exact integer arithmetic.

The checked source vectors extend to polynomial covariants by the
[cyclic highest-times-lowest presentation](physical-fk-frozen-six-physical-anchor-packets-20261119.md#evaluation-at-opposite-weights).
For each homogeneous target band, evaluation on its cyclic donor
tensor determines the polynomial equivariant map, so agreement at
the anchor proves equality on the full reduced cone. No inverse
momentum or extension through a thickening is implied. Polynomial
multiples of the spinor family also lift by central linearity.

[Exact witness, corrected operands and independent sign control](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-spinor31-corrected-lift-20261119/).
