# What a smaller constrained kernel would actually have to carry

Assume the [incoming comparison](FACTOR.md) and use its A=t d and
β with βA=d. This test works on K, not directly on the fields. A
head means modulo J, a socle means killed by all exterior charges
after setting momentum to zero. The rank r counts components **after**
incoming gauge, not charge multiplicity. Write u=2³².

## Which quadratic generators feed which cubic heads?

Dual to multiplication in Γ, the cubic dual sits in Sym³Σ with
every pair in the quadratic dual 55 + 462. Use the compact positive
form just for this character calculation. Normalize the Casimir
C(λ)=(λ,λ+2ρ) with unit orthogonal coordinates. On three spinors
the sum of the three pair Casimirs is the total Casimir plus three
single-spinor Casimirs, by expanding the squares. On a unit symmetric
vector in a fixed cubic type each pair has the same expectation.
Thus the squared projection weights onto the pair's 55 and 462 are

| cubic | C | 55 | 462 |
|---|---:|---:|---:|
| 1408 | 135/4 | 5/12 | 7/12 |
| 4224 | 195/4 | 0 | 1 |

Indeed C(Σ)=55/4, C(55)=18 and C(462)=30. The [integer check](incidence.rs)
computes dimensions and weights from the [archived highest weights](../minimal_tower/cost.log)
and rejects missing 462, swapped weights and unit shifts. These are
projection weights, **not** coefficients of the physical equations.
In particular 462 feeds both cubic types, and 55 feeds 1408.

## Charge-free costs and a generator exclusion

In the map β:K -> C₀ the head of the image is a spin subspace of
1408 + 4224. If a type of dimension d occurs, projection onto that
free H block is onto by Nakayama. It costs at least d·u generic
components in K, hence requires r ≥ (d-486)u. In particular:

* At r < 5146u at least one cubic type is absent from the head
  image. For such a type project β to that target; it lands in J.
  Then the linear part of βA on that target factors through the
  head of K. The incidence table forces a **462 in the head of K**.
* At r < 922u both targets are absent there, so both **55 and 462**
  are necessary in the head. These conclusions hold in particular
  for all ranks at most one full scalar and for the proposed 1728
  charge multiplicity. This excludes generating K by any number of
  scalar, vector, spinor, three-form and vector-spinor slots alone.
  It does not impose that list on the generators of M.

The forced heads cannot be supplied by a free summand of K. For any
H-map g:K -> H the composite gA kills d₂; its constant is zero
because the coefficient images of the linear part of d₂ span Γ₂
(multiplication Σ times Γ₁). Thus these head vectors map to zero
in every free projection. On the opposite end, βA=d covers the
**socle** of C₀ at the vertex by complementary words. For a missing
head type the corresponding projection of β kills the socle of
every free summand: positive exterior degree times the top word is
zero. The missing type must occur in the socle of the nonprojective
part. Equivariant free summands, if present, can be split off by
choosing complementary equivariant heads for a free projection.

More precisely, for each missing target the needed socle vectors can be
reached by **31** charges from the indicated heads: act on A of a
generator by the complementary word and then apply β. Their projection
cannot come from 32-fold words since the projected β lands in J.
Thus the obstruction tests actual length and adjacency as well as
characters. At 1728, [the count](incidence.log) gives a required
injection of dimension 2087354106351 in K with just 113245713
directions beyond it. These are algebraic dimensions, not allocated
matrices. Constructing a compatible action on that extension or
excluding it remains open.
