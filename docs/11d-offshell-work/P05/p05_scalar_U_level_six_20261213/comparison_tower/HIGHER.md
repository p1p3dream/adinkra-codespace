# A second, independent obstruction to resolving the Cartan kernel

Use M, W, V, S, Z, X* and the dilation of [CARTAN-DEPTH](CARTAN-DEPTH.md).
For the full saturated Cartan kernel there is also a nonzero class in
**H⁴(X*, M)**. Thus killing H¹ by an extension would not suffice.
All cohomology in this note is sheaf cohomology, not physical states.

## Isolate the degree

On each associated piece of S the Spin(11)-invariant cohomology in
degree i is the Spin(9) multiplicity of Λ^i V in W tensor R. The
dilation weight is 2(i+c) for field count c; on qS use the parameter
count plus two in place of c, from division by q. Equivalently
multiplying a long field by q subtracts two from its field count.
The filtrations here are dilation stable. Rational invariants and
weight extraction are exact, including on the long exact sequences.

At weight 10 only degree 1 occurs, twice. At weight 18 the only
associated contributions are:

| piece | R | effective c | degree | invariant dimension |
|---|---:|---:|---:|---:|
| qS scalar | 1 | 3 | 6 | 1 |
| qS vector | 9 | 4 | 5 | 1 |
| field | 16 | 4 | 5 | 1 |
| field | 16 | 5 | 4 | 1 |
| field | 36 | 5 | 4 | 1 |

These are associated terms, not five asserted survivors. In particular
the alternating sum in weight 18 is +1. [Character control](high.rs)
computes each multiplicity and checks the two ways of assigning long
weights; [log](high.log). The unweighted alternating sum is zero.

## Remove the degree-six ambiguity

Here we need the [actual parameter shear](../../p05_full32_cartan_nilpotent_wave_orbit-20261203.md),
not only its count shift. On qS in the parameter identification,
normalize the scalar by the trace so N_a(z_b tensor w) =
(a,b) sigma tensor w. This uses the archived rank increase on the
scalar and exactness of the 44 and 36, and the radical annihilation
that lets the formula commute through the active simple. The
Bockstein identification is equivariant because q is invariant.
An overall convention change does not affect invertibility.

For a nontrivial U action the same de Rham resolution used in
CARTAN-DEPTH gives the Chevalley differential: on invariant forms
with coefficients determined at zero, differentiate u -> exp(N_u)w.
The terms with diagonal translation action are still coinduced by
untwisting the coefficient action with exp(−N_u). The bracket terms
vanish since U is abelian. On V tensor Λ³V inside the vector piece
take the alternating 5-cochain

    c(x) = sum_i e_i tensor star(e_i wedge x),    x in Λ⁵V.

Its differential on six arguments is 6 times the Hodge star to Λ³V
inside the scalar piece, since the sign moving each omitted argument
back cancels its alternating sign. This is exactly the nonzero
connecting map between the one-dimensional invariant spaces of qS
at weight 18. [Signed control](shear6.rs) and [log](shear6.log).
The scalar and vector contributions cancel; H⁶ has no other source.

Thus for the actual S at weight 18 the invariant dimensions satisfy
h4−h5=1, so **h4 >= 1**. We need not assume that either remaining
field arrow vanishes. Passing from S to M is an isomorphism also in
degree four since K0 has depth ten. Equivalently H⁵_m(M) is nonzero,
or Ext⁶_T(M,T) is nonzero by local duality at the vertex. This does
not follow just from projective dimension nine.

## What this prevents

A punctured exact extension 0 -> M -> P -> F -> 0 can cancel the
degree-one class by a connecting map from sections. But if F extends
with depth at least five then H³(X*,F)=0, hence H⁴(X*,M) injects
into H⁴(X*,P). No extension of P of depth eight is possible in that
case, even if the sequence is nonsplit. In particular any finite
component repair by adjoining successive blocks with such quotients
fails for this kernel. This does not address alterations of the
generic embedding or an arbitrary new complex. It makes no claim
of strict closure on representatives or of a global kinetic action.
Run sh verify-higher.sh from this directory.
