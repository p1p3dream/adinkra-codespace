# The actual single117 submodule over all eleven momenta

This concerns **one specific copy**, not the 117 eigenspace. Use
the rational polynomial translation ring T in eleven variables, the
ordinary [linear pure-spinor comparison](OPPOSITE.md), and the
[accepted selected descent](../../p05_full32_standalone_117_punctured_null_review-20261208.md)
with its stated archive premises. Use Spin covariance and all 32
charges, not just a subgroup fixing a transverse axis. Write F for
the fraction field of T and delta for the chosen multiple of p².

There are two different answers according to what is required of
an off-shell object.

* As a polynomial charge module modulo gauge, tested against
  **invariant saturated submodules of intermediate generic rank**,
  the selected copy has a realization irreducible over rational T inside the
  ordinary incoming parent. Its equations have exactly the ordinary
  nonzero-null wave and no kernel off the cone. This is a symbol
  and a first-normal comparison, **not** a single-field action.
* It cannot give ordinary component supergravity irreducible over rational T
  through the vertex. Even a different finite presentation with this
  generic inventory has a gauge rank jump at least 42,966 and, with
  regular component equations, at least 66,781 zero-momentum classes.
  With the reflexive matched equation convention there is a separate
  failure of the actual comparison at zero, below. On the smooth
  null orbit a regular reciprocal Ward kinetic cannot both have just
  this wave and give its ordinary nondegenerate first normal.

## 1. Intersection, gauge and brackets

Use the free coefficient modules A^i and maps D_i of the
[ordinary incoming presentation](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md).
Set N = A³ / D₂ A² and let d:N -> A⁴ be induced by D₃.
The module N is torsion-free and reflexive: on the puncture it is
a bundle and its momentum resolution at zero gives depth at least
eight, as in [OPPOSITE](OPPOSITE.md). The map d is injective since
it is so generically. In particular this injection as modules is
**not** an assertion about the kernel after evaluation.

Take the generic selected equation image V in A⁴ over F. It is the
one determined by [single117](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
and its actual descent, with rational witness digest
536678635608d77762935a21dca7247a47f5bf1c54869dc598e9b7d5291ae3b0.
It lies in d(N_F): it is closed and the ordinary complex is exact
there, or use the projection of the pullback below. Put

    U = d_F^(-1)(V) inside N_F,
    M = N intersect U,        S = A⁴ intersect V,
    P = { a in A³ : D₃ a in S }.

These are finite modules over T by Noetherianity. They can equally
be defined with polynomial linear equations by clearing denominators
of defining rows of V and taking kernels, **not** by multiplying
the desired image by a denominator. Both quotients N/M and A⁴/S
are torsion-free. The actual gauge is

    M = P / D₂ A².

No old gauge was turned into a field and no field equation D₃ a=0
was imposed. V is invariant for the strict equation charges by
the selected ideal description. The ordinary geometric charges
on A^i anticommute with D, or intertwine after alternating suspension.
Since membership in S is generic membership, S, P, M are preserved.
The 32 brackets close on representatives before equations, hence
also on the quotient. This does not require closure on arbitrarily
chosen Cartan sections.

## 2. Why this is the selected lattice

On the punctured neighborhood of the accepted descent write E*, S*
for its selected field and equation bundles. Here stars mark the
puncture, not duality. There is a regular comparison E* -> N there:
on each root chart project the actual pullback pair (a,l) to [a].
Indeed the [chain projection](../../p05_full32_cartan_first_normal_naturality-20261203.md)
takes genuine boundaries into ordinary gauge. Its composite with
d is exactly the selected equation in I⁴ inside A⁴, because the
relative complex ends in degree three. On overlaps the projections
agree in N: their composites agree in A⁴ and d is injective
**as a module map**, also on flat charts. Equivalently they agree
generically and N is torsion-free. This proves descent, without
assuming the chosen sections are chain maps. Equivariance and
charge compatibility follow by the same uniqueness, using the
ambient equation action.

The equation bundle S* is a subbundle in A⁴ by the split chart
construction and the fixed ideal inclusion. The field comparison
is injective on every fibre: away from the cone use the isomorphism
onto S*; on it, any kernel must first lie in the selected wave.
There the projection is the actual isomorphism onto ordinary H³
by [punctured descent, section 3](../../p05_full32_standalone_117_punctured_null_review-20261208.md).
Consequently the field comparison too is a subbundle inclusion.
A subbundle is the intersection with its generic span, proving
agreement with M and S on this open.

Both intersections are reflexive. They are saturated in reflexive
modules and their quotients are torsion-free, so the depth lemma
gives S2. Thus they agree with the [reflexive prolongations](../../p05_117_matched_origin_extension_review_20261208.md)
also at zero. This is not an assertion of base change for submodules
at zero.

There are no extra bad nonzero momenta on extending to **all** T.
The torsion-free quotients are locally free in codimension one,
so their nonfree loci are closed of codimension at least two.
They are Spin invariant. Over an algebraic closure every nonzero
momentum has orbit of codimension one: at nonzero norm it is the
fixed-norm quadric, and at zero norm it is the punctured cone.
Thus both quotients are bundles off the origin. This argument uses
absolute orbit dimensions, not transitivity on rational points.
At every non-null point the ordinary d is an isomorphism onto
the closed equations, a subbundle locally there. Its inverse
carries S into M by the generic intersection, hence d:M -> S is
an isomorphism there. On the nonzero cone we are already in the
accepted open. The actual gauge specializes correctly away from
zero since A³/P = N/M is locally free there.

## 3. Dynamics, irreducibility and locality

On the punctured cone the kernel has 44+84 even and 128 odd
polarizations. On its normal trait the map into S has 256 simple
delta factors and 73,400,064 units. The first normal maps to the
ordinary one by the chain projection; see the [ordinary transport](../../p05_full32_pure_spinor_full_first_normal_transport-20261203.md).
The same statements about kernel and first-normal **image** hold
for the component rows in A⁴ by the subbundle property. Extra
cokernel directions of that target are not additional fields.
The ordinary normal pairing can be read on these waves at opposite
momenta. This does not identify S with the opposite field dual.

The field rank is 73,400,320. The proof of [matched saturated
irreducibility](../../p05_117_matched_saturated_irreducibility_20261209.md)
already excludes intermediate generic rank for fields alone: an
equivariant submodule on the generic norm shell is determined by
its fibre at the pinned point, by homogeneous descent. That fibre
is invariant under all charges and the full generic little group.
The two geometric 560s are exchanged over the rational norm field;
the actual cyclic copy has one of each. Thus the rank is zero
or full. Intersecting back or using torsion-freeness of the quotient
finishes the saturated assertion. This is not absolute simplicity
after adjoining a norm square root, simplicity at each momentum,
or absence of proper full-rank submodules. Nothing here follows
from a lower bound on the rank of selected pole columns.

A finite **unrestricted** polynomial field presentation exists if
desired. Take a finite generating set of P, close its span under
Spin (each polynomial has finite orbit span), and use the associated
free module B surjecting onto P. For incoming gauge take generators
of the kernel of B -> P together with lifts of D₂ on A². This
presents precisely M. One can take equivariant lifts by reductivity
on finite generating spaces. Lift the action on generators in the
same way, then extend T-linearly: the kernel is preserved and all
bracket defects are genuine gauge. Specialization of the cokernel
is right exact. Use B -> P -> A⁴ for the component equations.
This gives a polynomial presentation by existence, not a printed
basis of the enormous kernel. Dropping the new relations on B
would change the theory.

## 4. Why the ordinary vertex and action do not follow

The [gauge-only bound](GAUGE-JUMP.md) applies to M. In particular
P cannot be free at the vertex: if it were, the retained D₂ map
would have the old generic rank and could lose **at most** the old
88 there, since composition with P -> A³ can only decrease the
rank after evaluation. This contradicts 42,966. The [visibility
bound](INVISIBLE117.md) applies to every free-valued regular
equation system on M, including the actual rows just described.
Neither bound asserts a specific raw cohomology dimension.

Even changing to intrinsic evaluation M/mM -> S/mS does not give
the ordinary comparison. Its kernel is a quotient of Tor₁ of the
matched cokernel, whose [13 distinct types](../../p05_117_origin_basechange_20261209/receipts/relations.json)
have doubled first coordinates at least 8. This follows by
tensoring the short exact sequence, as in the [base-change
calculation](../../p05_117_origin_basechange_20261209/README.md).
Every [ordinary field class](../../p05_117_origin_ordinary_comparator_20261209/README.md)
has first coordinate at most 4. Hence the comparison to ordinary
H³ at zero is **zero**, not an isomorphism. This conclusion does
not require knowing which of the thirteen survive.

More generally any coherent pair with a regular comparison on the
puncture into this matched pair admits the same comparison into
M,S at the vertex: use adjunction with direct image, since these
targets are the reflexive direct images. The square commutes by
uniqueness. A comparison to N agreeing with this one off zero
therefore induces zero on specialized field cohomology as well.
This concerns comparisons of the off-shell arrows, not a mere
identification of two solution spaces on the punctured cone.

Finally, even a regular Ward kinetic K on this field lattice
not initially specified via the matched equations factors on the
normal trait if it kills the marked wave. In Smith bases K is
divisible by delta on the 256 crossing columns, so K D^(-1)
is regular there, where D is the selected map into S. Intertwining
holds generically and hence integrally. Applying the [opposite
kinetic test](../../p05_117_kinetic_test_20261209/README.md) under
its signed reciprocity and covariance hypotheses excludes retaining
both exactly that kernel and its nonzero ordinary first normal.
Neither the off-shell brackets nor a cross pairing of two distinct
parents evades this obstruction to a single-field action.
