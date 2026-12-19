# Repeated 01002 block: direct splitting recovery

Date: 2026-09-13. Read-only artifact recovery plus a bounded gate specification.
No scientific computation or GPU job was launched for this note.

## Decision first

A new projector census on the intact ordinary scalar U would repeat a question
already answered. `adynkra-11d-local-versus-rational-splitting-20260911.md`
proves that an even polynomial-local matrix P on U satisfying

```
P^2=P, [P,Q_alpha]=0 for all 32 charges
```

is 0 or I, with arbitrary theta-degree and derivative mixing allowed. At p=0,
U is regular over the contraction exterior algebra; its commutant has no
nontrivial idempotent. Constancy of the rank of a polynomial idempotent extends
this result to every momentum. The argument does not require a choice of
spinor metric or Lorentz frame. It survives the current source-variance audit.
This is indecomposability, NOT irreducibility.

The same saved note constructs nontrivial volume projectors after inverting
p squared. That localized splitting is also completed, and is singular on the
mass shell. Neither result identifies an off-shell supergravity summand.

The decision plan, section "September 11 direct splitting and positive
controls", explicitly records that a raw repeated-Lorentz-block projector
search is not the next experiment. Therefore no new raw-U matrix was launched.

## Concrete repeated-block inputs that already exist

The published inventory encoded in `src/eleven_dimensional_prepotential.rs`
contains 01002 with multiplicity one at degree 4, two at 6 and 8, three at 10,
four at 12, and five at 14 and 16, with upper levels obtained by duality.
Thus "the repeated 01002 block" is not a unique two-copy or five-copy object
without a degree and a coefficient-ring choice.

The best immediately reusable local block is degree 14, with five copies:

- `data/eleven_dimensional_spinor_bridge/level14_01002_highest_weight_kernel_{1..5}.i16le`;
- `src/eleven_dimensional_spinor_bridge_kernels.rs`, `L14_01002_FIXTURES`;
- `results/adynkra_11d_first_momentum_kernels.json`, the exact raising receipt;
- `results/level14_first_momentum_crosschecks/01002.json`, the independent
  numerical proposal only, not its exact certificate.

Its highest-weight coordinates are (4,4,2,2,2), its weight space has 56,758
coordinates, and the raising system has 155,704 rows. The five highest vectors
are not themselves complete 17,160-dimensional irrep embeddings or projectors.

Other saved copies include degree-12 integer fixtures, degree-18 fixtures, and
five degree-16 copy files under
`results/q2_stage/pa_globality_level16_legacy_exact/01002.kernel.bin.copy*.i64le`.
Their existence does not join their multiplicity bases to one another.

## An actual Clebsch channel is present, but it is not a reduced Q matrix

The following channel is already certified:

```
V_01001 -> S_32 tensor V_01002
```

at the level of abstract highest vectors and each of the five degree-14
exterior embeddings. Inputs are:

- `results/adynkra_11d_first_momentum_01001_from_01002_abstract.json`;
- `results/adynkra_11d_first_momentum_01001_from_01002_copy{1..5}.json`;
- `results/adynkra_11d_first_momentum_couplings_all.json`;
- reconstruction in `src/eleven_dimensional_level16_couplings.rs`.

The abstract highest-weight domain has 427 coordinates in 32 source weight
spaces. Its dependency check is rational, not merely modular. Copy 1 alone
has 2,083,527 coupled nonzero terms and zero exact raising residuals. Calling
this a "5 by 5 Q matrix" would confuse a tensor-product embedding with the
actual supercharge arrow between adjacent scalar-superfield levels.

The existing normal-order primitives `right_wedge_normal_order` and
`right_contraction_sign` can apply the exterior symbol after the tensor
coupling is reconstructed. They do not by themselves fix the ordinary-source
Q versus formal D variance, or the momentum term of Q.

## Smallest useful missing numerical interface

If a specified constrained carrier needs this degree-14 block, the first small
export is a multiplicity reduction of the actual exterior arrow, not an
idempotent solve on isolated highest vectors.

For the already available 01001 channel, let T_i be its coupled highest vector
in S tensor Lambda^14 S. Apply the chosen exterior wedge to T_i, and expand the
result in a COMPLETE, normalized two-copy 01001 highest basis of Lambda^15 S:

```
wedge(T_i) = sum_(j=1,2) J15_j W[j,i],  i=1,...,5.
```

This exports one exact 2 by 5 matrix W. The two degree-17 01001 fixtures are
available, but converting them into degree-15 fixtures requires the explicit
invariant exterior-duality normalization and source convention, not plain
complement by assumption. Alternatively generate and certify the two
highest vectors directly at degree 15.

A second 2 by 5 channel can be obtained by invariant contraction into degree
13, whose two 01001 highest fixtures are already in
`data/eleven_dimensional_bridge/level13_01001_highest_weight_kernel_{1,2}.i16le`.
The invariant charge identification used for contraction must be frozen.
These are symbol/coaction matrices; the full momentum-dependent Q join is an
additional identity, not implied by highest-weight covariance.

Acceptance for either export requires exact equality on EVERY output
coordinate, full target-copy independence, explicit common rational
normalization, and a changed-coefficient control. A selected minor only proves
independence, not equality. Existing coefficients may need a factored GPU
reconstruction of millions of terms even though the answer has ten entries.
No claim is made that this is an immediately tiny runtime.

I did not find a saved receipt that exports these matrices as complete
adjacent-level Q multiplicity maps in the pinned ordinary-source convention.
The existing first-momentum parent residuals cannot be silently substituted.

## What a genuinely new bounded projector gate would require

Choose the carrier FIRST, for example a fixed constrained subquotient C/G with
exported source restrictions, gauge image and induced Q maps. Raw U is closed
negatively in the polynomial category. A fixed-momentum slice has only its
little-group symmetry, not the full Lorentz decomposition used above.

In a declared level-preserving truncation, introduce a 5 by 5 block X on the
retained 01002 multiplicity and a block Y for EACH retained adjacent irrep.
For the displayed channel, the equations include

```
Y W - W X = 0.
```

Incoming arrows, other adjacent irreps, momentum-dependent terms, constraints,
and gauge descent supply separate equations. Solve the simultaneous LINEAR
commutant first, check it is closed under multiplication in the fully declared
carrier, and only then solve P^2=P in that algebra. A single 2 by 5 channel is
only a necessary restriction. It is not an endomorphism algebra of a closed
supermultiplet and its idempotents are not splitting witnesses.

A nontrivial full projector would establish a splitting of that specified
carrier. A bounded negative result would establish only the absence of a
projector in that tested span. It would not exclude nonsplit extensions, and
would not prove irreducibility.

## Recommended next action

Do not spend GPU time recovering the already excluded raw-U projector.
Complete the actual source/physical convention join and select the constrained
carrier before exporting the 2 by 5 multiplicity interface. For the present
intrinsic-image physical submodule, the open splitting question is whether its
extension has an invariant complement. That question requires its extension
maps, not another census of the bare repeated Lorentz inventory.
