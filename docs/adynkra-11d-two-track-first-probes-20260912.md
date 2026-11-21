# First bounded probes on both tracks

Status: vector inventory and chiral-coordinate prototypes validated.
No new suite or 11D construction is claimed.

## A: vector-valued parent inventory

The [11D scan, Table 3 and section 4.6](https://arxiv.org/pdf/2002.08502)
lists the vector-valued superfield among four bosonic candidates meeting
the stated graviton/gravitino/three-form level criteria. It also identifies
the 429 torsion channel missing from the scalar at level 16, alongside the
4290 channel that is present. This motivates a small inventory preflight,
not an assumption that changing the parent alone repairs the fixed-target
obstruction.

cuda/vector_parent_inventory.cu tensors all 33 existing scalar levels with
the scalar, vector and spinor. It uses signed shifted B5 Weyl orbits,
including singular-weight removal and coincident-term cancellation.
Exact GPU factor cancellation evaluates Weyl dimensions without large
intermediate rational products. Every individual tensor product and every
complete level is checked for dimension conservation. Published Table 3
scalar/vector counts and Table 5 spinor counts are independent controls.

The input contains 1382 Lorentz-inventory rows. Host preparation only
parses and serializes existing labels, multiplicities and reference level
dimensions. All tensor decomposition and dimension arithmetic is on GPU.
The output records nine selected target multiplicities across all levels,
including 429=(11000) and 4290=(10002), and the per-input decompositions.

Stop after this inventory. If the vector supplies a new relevant channel,
the next gate is a specified supergeometry/constraint/target construction
with actual operators. No gauge symmetry, torsion constraint, auxiliary
completion or irreducibility theorem follows from channel availability.

Result: all 4245 dimension checks passed, with 4146 changed-dimension
controls detected. The scalar has 0 copies of 429 and 3 copies of 4290
at level 16; the vector has 4 and 13, respectively. Published controls
passed, both full sanitizers reported zero errors, and four payloads
match: eddb88c9e81a317c519502bca7f20ca9a87e6a8df9bcdbc5d5c9eea1040b8b0e.
Artifacts and input source bindings were verified locally. The source
extension supplies new representation channels but is not a completed
supergeometry or a way around the unchanged-target strict-parent theorem.

## B: global chiral coordinates for the existing 4D benchmark

The historical Rust adynkrafield operator normalizes compensator bases
after momentum evaluation. Its seven successful fibers do not themselves
prove global polynomial equivalence. The new prototype replaces that
particular potential source of momentum-dependent pivoting with fixed
polynomial coordinates.

Set t_ab=(i/2)p_ab and S=sum theta^a t_ab bartheta^b. Then S cubed=0
because there are only two independent theta variables of each chirality.
Construct H_plus=2I+2S+S squared and H_minus=2I-2S+S squared. The proposed
identities are:

    H_plus H_minus = H_minus H_plus = 4I,
    Dbar H_plus = H_plus partial_bartheta,
    D H_minus = H_minus partial_theta.

The fixed four columns Dbar_1 Dbar_0(theta^I bartheta^0 bartheta^1)
equal the corresponding exp(S) columns, and similarly for antichirality.
Thus these coordinates, if the identities pass, require no division by
momentum. They remain defined at zero and null momentum. Pure-theta
restriction is a left inverse; the published top-component factorial can
be included by a constant diagonal rescaling.

cuda/fourd_chiral_polynomial_coordinates.cu checks all coefficients in
the four-variable exponent box 0..2 per variable. This is complete for
these products: each H has only multilinear momentum monomials, while
the products under test multiply at most two such factors. There is no
interpolation. Integer entries are bounded by 266 directly from the finite
construction; accumulation lengths fit signed 64-bit integers comfortably.
An altered constant coefficient must fail the identities.

All 134784 scalar coefficient checks passed. Both full sanitizers reported
zero errors, all four payloads match, and the altered coefficient produced
15 nonzero residuals. Maximum actual integer coefficient was 2. The payload
SHA256 is bc18ef00bd41f444d8ecfd3d3a894e488489064a9cf136a689002f7ba8aff1c1.
Sources, binary, reports, logs and payload hashes were verified locally.
This establishes only the displayed coordinate lemma. The constant graviton Clebsch
basis, full old-minimal equation, gauge join and source-bound comparison
to the historical implementation are separate remaining gates. In
particular no full 4D equation certificate or 11D conclusion is implied.

## Queue

Both prototype runners use the existing single GPU lock and four modes:
full memcheck, full synccheck, device, replay. They leave the active
83-suite index and large in-flight construction sources untouched.

## B follow-up: polynomial equation and genome-coordinate join

The translated old-minimal Euler/gauge operator passed all 3840000
coefficient checks of E K=0, with 1064 uncompensated negative-control
residuals. Four identical payloads and both full sanitizers passed.
The expanded Euler matrix has degree four, so no degree-two interpolation
premise is used. Independent action variation remains a separate test.

The next queued global-coordinate probe constructs U4=4U and constant P
from the historical H Clebsch convention, all 16 genome blocks and the
already verified chiral exponentials. It checks:

    P U4 = 4I,
    U4 (P E3 U4) = 4 E3 U4,
    U4 (P K3) = 4 K3.

Here E3=3E and K3=3K. Therefore E_AF=(P E3 U4)/12 and
K_AF=(P K3)/3. The displayed identities and E3 K3=0 imply E_AF K_AF=0.
This last consequence is algebraic, not a separate materialized product.
All 11400000 coefficients are checked, with an altered projection as a
negative control. Sparse row/column indices are constructed on GPU;
integer coefficient products and sums are on GPU as well. The host only
serializes existing block metadata, reads inputs, compiles and records.

Momentum exponents are stored in a four-variable box 0..4. Each actual
nonzero convolution term is checked before addition to exclude index
carry or unrepresented higher exponents. The finite inputs have small
integer entries and sparse supports; signed 64-bit products and sums have
ample headroom. No inverse momentum is introduced. The exact boundary is
transport of the translated 4D operators, not an independently replayed
historical implementation and not an 11D equation certificate.

## A follow-up

The specified first-Bianchi gate is recorded in
adynkra-11d-vector-parent-first-bianchi-gate-20260912.md. It requires
actual source-bound projections and normalizations before a production
launch. The inventory alone does not establish those maps.

The separate quadratic-action probe subsequently passed all5760000
Hessian coefficient comparisons and formal graded self-adjointness.
Both sanitizers are clean and all four payloads match, with32 mass-term
mutation residuals. Maximum momentum degree4, including12 quartic entries,
confirms that the historical degree-two interpolation argument is not a
sufficient proof. The full coefficient test replaces that argument for
the translated action/Euler pair. It does not independently replay the
historical Rust implementation or construct an11D action.

The genome-coordinate probe passed all11400000 checks, with no residuals
or exponent/capacity guard failures. Maximum checked coefficient192.
Both sanitizers passed, four payloads match, and the projection mutation
was detected. Payload SHA:
10d8bc3346763ac0b9d6eecf69b71c3d30f4f9a88dd44bb4b8f60d160172deb0.
All local artifacts and historical genome source bindings were verified.
The coordinate transport is now global for the translated operator pair.
No new suite is sealed and the independent historical implementation
comparison remains unclaimed.
