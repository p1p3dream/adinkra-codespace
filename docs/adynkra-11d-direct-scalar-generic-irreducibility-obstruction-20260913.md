# A stopping theorem for direct scalar embeddings at generic momentum

## Precisely stated category

This concerns one ordinary scalar superfield, with its fixed polynomial
D/Q action, over complex momenta. The proposed representation is an actual
Lorentz- and SUSY-invariant **subspace/submodule** of that superfield.
At generic nonnull momentum, irreducible means simple under the complex
supertranslation Clifford algebra together with the Spin(10) stabilizer.
There is no quotient by prepotential gauge transformations in this test.
The standard 65-dimensional primitive theta-16 graviton is retained as
independent undressed data.

This is not a theorem excluding all 11D supergravity formulations, all
parents, massless-only representations, or local indecomposable modules.
Generic splitting after localization is not local polynomial splitting.

## Complete multiplicity-space inventory

The regular Clifford realization is Mat_N, N=65,536. One regular action
is the supertranslation action. Its multiplicity space is the minimal
Clifford spin module, or its dual depending on the row convention.
The Spin(10) action on this space is computed from its actual Fock weights
and charge q, not inferred from the scalar superfield's level inventory.

For a state mask u the doubled weight is
(popcount(u)-8, sum_(a in u) w_a,2, ..., sum_(a in u) w_a,5),
and q is the already bound signed occupation charge. The producer applies
all 1,920 D5 Weyl terms to each dominant weight in the actual 65,536-state
character. Exact Weyl dimensions sum to binomial(16,8+q) separately in
every charge sector, proving completeness.

There are 27 (q,irrep) channels, each with multiplicity one. They contain
23 distinct Spin(10) types. Every copy of a given type occurs at the same
absolute q. The only repeated types are:

- trivial, at q=+/-8;
- 120, at q=+/-6;
- 770, at q=+/-4;
- 4312, at q=+/-2.

Other equal numerical dimensions need not mean equal irreducible types;
the full five-component highest weights were compared on the device.
There are zero isotypic pairs at different absolute charges.

The weighted-character calculation also gives the eigenvalues of the new
scalar B on each channel, since it commutes with Spin(10) and each channel
has multiplicity one. That spectrum is useful, but not needed for the
following obstruction.

## Why generic irreducibility requires one absolute-charge shell

By the matrix-algebra decomposition, a simple super-little-group module
inside the regular module has form S_Q tensor R, with R one irreducible
Spin(10) type in the multiplicity space. It may mix equivalent copies.
The complete inventory proves that all those copies have the same q^2.
Therefore every vector of such a simple module is annihilated by

q^2-a^2 s, for one a in {0,1,...,8}.

This does NOT assume that a submodule is preserved by every commuting
ambient operator. In particular q itself can move a diagonal mixture of
its +a and -a copies. The conclusion uses the stronger, checked fact that
q^2 is scalar on the entire isotypic component, including all its copies.
Dualizing the multiplicity space does not change absolute q.

## Independent finite exclusion of the 13-parameter class

Fix combined degree theta - 2 momentum = 16. The complete prior inventory
has 13 correction parameters. On the transverse highest graviton h0 at
p=e, every possible correction evaluates into the span of the eight
constructed D5-highest-54 target vectors. Scalar targets vanish on this
component, and the two source copies mapping to the same 935 target at
k=4 still give only its one 54 ray line. Allowing all eight coefficients
independently is an upper bound on all actual source-map evaluations.

Let H0,H1,...,H8 be their bound Clifford matrices, with H0 the fixed
leading graviton. For each a=0,...,8, retain only matrix entries with
output absolute charge different from a. Nine selected entries give a
9-by-9 integer matrix of coefficients across H0,...,H8. The determinants
modulo 65,521 are respectively

44996, 58750, 35665, 60480, 17844, 17844, 17844, 17844, 17844.

Each is nonzero. Both inverse products are checked independently, with
1,458 total inverse entries checked and changed-entry controls failing.
The selected original cells and all integer minors and modular inverses
are exported. These are characteristic-zero rank certificates, not
absence of solutions in a random finite-field sample.

Consequently no nonzero combination in this nine-dimensional span can
be supported on a single absolute-charge shell. In particular no choice
with the leading H0 coefficient fixed to one can do so. The homogeneous
13-parameter direct-embedding class cannot generate a simple generic
super-little-group module. More source joins inside this same class
cannot reverse this obstruction.

## Extension using the previously proved formal-lift obstruction

A separate previously bound theorem, in
`adynkra-11d-scalar-polynomial-full-graviton-proof-20260913.md`, excludes
all nonzero operators P(q,s) admitting regular formal continuations
U_h(t)=h+O(t) for every independent undressed graviton datum h.
Its finite certificate is the complete 17-root support of the primitive
h0,h5,h10 descendants. It allows corrections at arbitrary theta degrees
and positive momentum orders; it is not restricted to the 13 parameters.

Suppose a direct Lorentz/SUSY-invariant scalar submodule with those regular
formal lifts were generically simple. The preceding complete isotypic
inventory forces q^2-a^2 s to annihilate it for some a. The value of a
is constant on a dense generic set: there are only nine possibilities,
and an irreducible momentum parameter space cannot be a finite union of
proper closed zero sets of these operator identities. Equivalently one
can work on a generic formal nonnull ray, where the finite spectral type
is constant. Thus the identity applies to all the formal graviton lifts.
But q^2-a^2 s is a nonzero operator, contradicting the previously certified
17-root obstruction.

Therefore the same **generic simplicity** criterion is impossible for
any direct ordinary-scalar submodule with these undressed regular formal
lifts, even if its other constraints and corrections are inhomogeneous.
This extension does not classify arbitrary common-parent constructions.
It is conditional on the explicitly retained direct-submodule and
undressed-leading-data hypotheses.

## What this does and does not change

The smaller module and its two polynomial constraints remain valid.
They give a proper reduction, but this stopping theorem explains why
continuing that direct-embedding program cannot reach the generic-simple
finish line under the retained hypotheses.

The relevant next route is a gauge subquotient/prepotential complex, a
changed parent, or a changed leading-data requirement. Merely adding more
inhomogeneous scalar constraints while retaining all hypotheses does not
escape the formal corollary. A formulation supported only on the null cone
also lies outside the generic-nonnull conclusion. Whether Gates's intended
irreducibility is local indecomposability, a gauge-quotient notion, or this
generic criterion must not be silently conflated.

## Validation

Character v2 payload:
29cd4fcdbbc605b33ecb063639f6e82bdcd23809bb24ff589abf84a71dfc3ffe.
Nine-minor payload:
d897ea71126c40f1e6376c25ceff146ecd2316ef6301ad7607be31bf1d48738d.
Both pass memcheck, synccheck, normal execution and byte-identical replay.
Scientific arithmetic and comparisons run on the GPU; proof assembly,
compilation, orchestration and hashing are host operations.
