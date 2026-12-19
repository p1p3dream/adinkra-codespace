# The theta-eleven line is obstructed before the second row

The second scalar required by [GD-ORIGIN](GD-ORIGIN.md), if the
discarded image is free, must now be **one line in the two-dimensional
theta-five space**. Both or neither at full order would disprove
freeness. Exactly one would only pass this scalar test.

## First differential in the Cartan complex

Write b5 and b11 for the invariant Cartan ghost-three classes, the
subscripts denoting theta degrees. By Cartan Gorenstein duality
(ghost degrees add to 6, theta degrees to 16), b5 pairs nontrivially
with b11. The linear part of the momentum differential is, up to
sign, multiplication by the vector of Koszul cycles psi=lambda
gamma theta. The vector quadrics vanish on the Cartan cone. The
bilinear is symmetric in its spinor slots so is not an alternating
Koszul boundary. The vector occurs just once in the spinor square.

In the Cartan strand of total degree six the vector multiplicities
by ghost number are (0,1,2,0,0,0,0), by the [fold](gd_b11_strand.rs)
and [table](gd_b11_strand.log). In particular every vector y at
ghost 2, theta 4 is a cycle. The strand reader is confined to this
completed degree-six output; a draft also requested degree eight
beyond its table range. For degree eight use the separate invariant
checks below.

The [incoming certificate](gd_b11_source.rs) and its [run](gd_b11_source.log)
give a vector y for which the invariant contraction psi.y is nonzero.
At the pure spinor of mask 31, a covariant in B_j with values in W
is a highest vector of weight j times the spin highest weight in W.
Conversely every such vector defines the covariant by the Cartan
power realization. The certificate clears the reconstructed vectors
to integers, checks the five raises exactly and contracts with twice
the Clifford metric. The five single-flip coefficient at masks
(15,23,27,29,30) is -120. The other basis product is zero.
The product is the unique scalar at B3 theta 5, and B2 theta 6 has
none, by the upper bounds from the modular highest systems in that
run. Hence psi.y is a nonzero multiple of b5 in cohomology.

Consequently the contraction of (psi b11) with y is nonzero by
associativity and duality. No sign choice in the momentum term
changes this. The first-order equation for b11 has no solution:
a d-boundary would pair to zero with a cycle. This also excludes
a literal joint lift, since G sees only the Cartan component.

## Independent controls

[Opposite calculation](gd_b11_check.rs) first checks the signed
five-letter output in the incoming log, with a mutation deleting
the five-single-flip term. Then it uses the opposite extreme
argument rather than the incoming 350-position system. The
vector-harmonic input of coefficient degree two has extremal
weight (0,-2,-2,-2,-2). The necessary equations of [GD-CUBIC](GD-CUBIC.md)
leave exactly two columns on 56 positions, as required by the
characteristic-zero count. Recover the remaining ten vector
coefficients by lowering and check the full tensor equations.
Use the actual c31 momentum wedge as psi. Pair the vector tags
by the inverse of the antidiagonal form obtained by contracting
their symmetric matrices with the two spinor symplectic forms.
Both resulting products in this different basis are nonzero at
the complementary masks (1,2,4,8,16), and both obey all five
lowerings [log](gd_b11_check.log). The incoming exact integer
witness is primary. Neither calculation uses an exploratory table
as proof. The Cartan component at degree five has a separate
[all-orders lift](GD-CARTAN5.md); this is not a joint conclusion.
