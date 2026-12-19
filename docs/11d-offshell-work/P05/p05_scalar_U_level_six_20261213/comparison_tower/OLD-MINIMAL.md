# The constrained exception occurs for the actual old-minimal gauge quotient

This tests [the comparison mechanism](UNIVERSAL.md), **not** a dimensional
reduction of the eleven-dimensional pure-spinor ring. Work over the
completed four-momentum ring, complexifying 4D N=1, with H₄ the order
on the four charges (regular rank 16). Use the [literal old-minimal
gauge maps](../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs)
of the [calibrated control](../old_minimal/README.md). No kinetic
or wave calculation is repeated.

**Result.** For this field quotient M₄ of generic rank 24 there is a
strict comparison to a minimal charge-free reference N₄ of generic
rank 160 and a sequence

    0 -> K₄ -> M₄ ⊕ H₄^{14} -> N₄ -> 0.

It splits over momentum, not over H₄. K₄ is momentum-free of rank 88,
so it cannot even be projective over H₄. This is an existence proof
by lifts, not a printed 248-row transformation table. N₄ is defined
below from the gauge relations; it is not a second supergravity theory.

## 1. Actual local gauge resolution

Use the four H prepotentials (64 coordinates) and the two independent
chiral scalars (4 each) in the archived bases. The parameters are four
independent complexified spinor slots L (64 coordinates). The first two
slots each contain a four-dimensional chiral submodule killed by the
last two D's; for the last two slots exchange the pairs. These are
16 independent unit-pivot identities by the [chiral frames](../compensator/README.md).
They annihilate the vector variation immediately. In the compensator
variation commute the single D through the opposite double derivative:
each mixed anticommutator is central and the remaining opposite derivative
kills L. They are therefore identities over the full ring.

At zero the gauge matrix has 40 pivots. Remove these unit pairs and
the 16 identities. The remaining eight columns map into 32 field
coordinates. To compute their linear symbols, restrict the derivative
to the constant kernel and project away the constant image. This is
independent of continuations of either basis. [Exact computation](old_extension.rs)
retains the original signs, extracts 12 times the linear term by
8(G(1)-G(-1))-(G(2)-G(-2)) on each axis (degree ≤3), and uses only
integer elimination. The metric columns in the momentum order are
identified by pivots 4,8,20,24. Their 16 first coefficients span
dimension 10 and have the six alternating relations. The spinor
columns (6,10,12,28) span dimension 16. The two parities are disjoint.
Thus the symbols are precisely the symmetric and spinor gradients
up to choice of basis. Each single axis has joint rank eight. A minor
with nonzero leading term proves injectivity over the ring. Hence this
is an exact incoming resolution with Tor₁ of dimension eight and no
higher Tor. The field fibre has dimension 32, not 24 or the ordinary
26-dimensional kinetic kernel.

## 2. Count the relation generators over the charge order

Let R₄ = Ext¹(M₄,H₄), computed over H₄. As in the eleven-dimensional
proof, coinduction gives the momentum Ext¹. The symbol calculation
leaves a vector V of dimension four and both Weyl spinors Σ of total
dimension four at the top over momentum, then Λ²V of dimension six.
Quadratic and higher momentum terms vanish. The reduction to Tor₁*
is onto by projective dimension one over momentum. In the [charge
table](old_extension.log) on Tor₁ each spinor pair maps nontrivially
to the vector, and the vector maps to zero, after taking out the
identities. An overall suspension sign has no effect. Dually V generates
both spinors. Its momentum multiples generate the six. Thus the right
H₄-cover has four generators. The spin and exterior parities exclude
any map from V to Λ²V by a single charge, and mR₄ is killed by charges.

With V=(2,2), the first arrow V times a left charge contracts the left
doublet by epsilon and leaves the right one, and vice versa. The two
nonzero multipliers are absorbed in the two spinor bases. This costs
16-4=12 linear relations. In the next layer there are 16 possible
spinor-charge products. The same-chirality brackets kill the eight
mixed outputs: apply the square of one charge to a vector with the
complementary index. Opposite-chirality brackets define four independent
momenta and impose no further degree-two relations. The remaining
two doublet squares must lose their two scalar traces to leave
(3,1)+(1,3). The check computes ranks 8 and 10 directly. No cubics
are needed: the momentum multiplication on V is alternating, so
e_i p_i=0 in an orthonormal frame; for that fixed nonisotropic e_i
its four charge images span Σ. Centrality kills Σ times all momenta,
and the entire second layer is spanned by V times momentum. Thus
there are exactly 14 generators of the relation module.

## 3. Realize the comparison and test splitting

Take the minimal right H₄ presentation with 14 relations and four
generators of R₄. Dualize it to define the incoming two-term complex
of N₄. Over momentum the right presentation reduces to that of R₄
with ordinary gradient transposes, unit pairs and redundant relations.
Hence the dual is injective and N₄ has rank (14-4)16=160. There is
no H₄-free field summand: the kernel of the right relation cover is
in its radical by minimality. An onto map N₄ -> H₄ would instead
give a kernel vector with a unit coordinate.

To compare, use any free H₄ resolution of M₄. Lift the four generators
to dual degree-one cocycles representing the identity on R₄. The 14
relations on them are coboundaries, and choices of primitives give
the degree-zero map. Dualizing gives f:M₄ -> N₄; it is an isomorphism
on Tor₁ by reduction of Ext¹, as this is the final positive momentum
degree. Add the entire free cover of N₄ to f. The Tor sequence gives
a momentum-free kernel and injectivity on the kernel fibre. Exactly
as in UNIVERSAL, an extension with this injection has only alternating
linear rows remaining on the vector. Both middle and target symbols
are symmetric gradients, so the alternating rows vanish and it splits
over momentum. A charge-linear section would force f onto by the
no-free-summand argument there, contradicting 24 < 160. Finally
24 + 14·16 - 160 = 88, not divisible by 16. A projective over the
local order would be free. Finite charge projective dimension is also
impossible for this kernel by reduction to the exterior algebra.

The test shows that discarding all nonprojective kernels would reject
a known off-shell example. It does not imply that an eleven-dimensional
kernel with the required properties exists.
