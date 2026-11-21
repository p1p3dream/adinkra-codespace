# Row-generated gauge quotient: a bounded alternative gate

September 13, 2026. Proposed construction category, not a computed result.

## Algebraic setup

Let C be the actual Q-stable two-constraint scalar source over R=k[p], and
let E:C->T be a declared Lorentz-equivariant polynomial extraction. A
single highest row is not yet the complete equivariant E. For such a map
set

    G_E = intersection over finite Q words w of ker(E Q_w).

G_E is Q-stable: multiplying a word by one more Q gives another word.
It is Lorentz-stable if E includes its complete Lorentz row orbit. Thus
C/G_E is a genuine source gauge quotient, whether or not ker E alone is
stable. No target closure ansatz is needed to define this quotient.
The hard questions are an explicit finite presentation, its physical
comparison, locality of gauge generators, and its generic/simple or local
indecomposable structure. Defining G_E is not solving those questions.

## Exact finite word bound for this fixed extraction

The source obeys the polynomial supertranslation Clifford relations, with
central momentum coefficients. Every Q word reduces to an R-linear
combination of ordered square-free words Q_I, I subset {1,...,32}. Thus
in this FIXED source/extraction problem it is enough to intersect the
2^32 kernels ker(E Q_I), with word length at most32. This is a genuine
completeness bound from the algebra, not an extrapolation from zero tests.
It is computationally enormous and does not bound every conceivable
parent construction or provide a minimal gauge-generator degree bound.

Define the finite polynomial observation map

    F_E(u)=(E Q_I u)_I.

Then ker F_E=G_E and C/G_E is isomorphic to im F_E. Multiplication of a
word Q_I by Q_alpha, followed by the same Clifford reduction, induces
explicit polynomial supercharge maps on these output coordinates. On the
image they satisfy the full source anticommutator identities automatically.
Use engineering shifts |I|/2 and parity shifts |I| mod2 for these output
components. Antisymmetrized PBW words give the covariant exterior-spinor
basis; conversion from ordered words is polynomial and triangular in
momentum and word length. The induced action is defined by
T_alpha F_E(u)=F_E(Q_alpha u), fixing its order convention unambiguously.

This is a nonfree image-module construction, not a claim that all output
coordinates are independent auxiliary fields. It supplies no physical
action, minimal presentation or irreducibility theorem by itself.

The practical use of this observation is to reduce the row module using
existing representation blocks and exact relations, NOT to materialize
2^32 words. Any shorter claimed stopping point must have an invariant-span
or relation certificate. A new row being dependent at a few sampled
momenta is insufficient for polynomial closure.

## Why generic row support is a useful finite diagnostic

At nonnull momentum, the existing exact Clifford bridge identifies the
regular source with Mat_65536. Its multiplicity space has the already
certified finite Spin(10) inventory. The dual Q/Lorentz span of the
restricted extraction rows determines the generic quotient C/G_E.

A possible bounded next computation is to determine which of those
multiplicity-space isotypic components the ACTUAL restricted rows see.
This is not their theta-level Lorentz inventory. Both the constrained
source restriction and the correct invariant dual pairing are required.
Repeated equivalent copies require a multiplicity-rank test, not merely
nonzero detection. One-dimensional tests on each inequivalent sector can
exclude a generic-simple interpretation but cannot establish it when
multiplicity is unresolved.

This diagnostic could tell whether a chosen source extraction already
selects one generic simple quotient, or necessarily combines several.
It would be more directly related to irreducibility than extending another
small target component family. It is a proposal only: no such rank or
support calculation is claimed in the current45/560 survival receipt.

## Mandatory stopping boundaries

- Reuse the existing Clifford and full multiplicity inventory certificates.
- Do not rebuild all2^32 scalar coordinates or a general symbolic platform.
- Freeze a finite support/rank test before a GPU launch.
- Generic rational projectors are not polynomial-local gauge maps.
- Clearing denominators changes images at singular fibers; explicitly track
  origin and null-cone behavior rather than claiming global equivalence.
- Any physical interpretation must join the quotient to the graviton,
  gravitino and three-form sector. A generic simple quotient alone is not
  an off-shell supergravity formulation or an extension of its equations.

The present known source channel is nonzero, which makes this question
nonvacuous. It does not answer any of the required support/rank questions.

## Reviewed physical anchor and executable prerequisite

The independent review recommends E=W_lin(p) pi_h, where pi_h is the
invariant-dual extraction of the selected primitive theta16 graviton copy.
W_lin is the full ordinary linearized Weyl-curvature symbol over k[p],
with neither p²=0 nor Einstein equations imposed. It removes ordinary
metric gauge and conformal trace directions and retains the physical
null graviton curvature under the declared component comparison. This is
an anchored starting observation, not proof of the full physical multiplet.

The generic nonnull row module is54. Its source-state fixture must NOT be
reused as its extraction matrix without an invariant-dual/inverse-Clifford
join. The pairwise inverse bridge makes that interface finite and small.
The complete54 family has no odd source-matrix support; the audit is
checking transport of this structural zero to the inverse-dual convention.
Do not launch provisional odd-charge screens merely because those
multiplicity sectors are small.

After the dual join, a rejection needs only two certified nonzero restricted
cells in inequivalent retained multiplicity types. A positive simplicity
claim needs full coverage and repeated-copy rank. All tests must use the
actual two-constraint kernel, not just the ambient regular source.
