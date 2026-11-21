# Vector-parent first Bianchi gate

Status: both zero-momentum leading blocks have exact kernels.
The original17-dimensional ansatz has a five-dimensional surviving space.
See adynkra-11d-vector-parent-mixed-leading-kernel-20260912.md for the
completed calculation and remaining normalization/quotient boundary.
This is not an unrestricted parent theorem or an irreducibility claim.

## Source-defined constraint

Cederwall, Gran, Nilsson and Tsimpis give the dimension-one-half constraints
on dimension-zero torsion deformations in their equation (3.1): the
(10003) projection of D Y vanishes, while the (11001) projections obey
Y^1 = X^1/7. Their normalizations are fixed by Appendix B, not arbitrary
choices of Clebsch bases. Equation (3.2) specifies vielbein redefinitions.
They distinguish this deformation problem from an off-shell formulation.
[Primary source, sections 3 and B.1](https://arxiv.org/pdf/hep-th/0409107).

## Our bounded experiment

Work over the complexified flat supersymmetry algebra. Start with the
unconstrained vector-valued superfield V tensor U. At theta degree 16,
its inventory contains four X=(11000) channels and thirteen Y=(10002)
channels. This supplies a 17-parameter leading-symbol ansatz, NOT a
17-parameter classification of all local torsion operators.

Build actual highest-weight projections Pi_X,i and Pi_Y,j. Their input
is the entire degree-16 vector-valued coefficient space, not just one
chosen copy from each repeated Lorentz block. At zero spacetime momentum,
spinor differentiation relates degree 17 to degree 16. Define the
necessary-condition matrix on the complete degree-17 source by

    R(c) = ( Pi_(10003) D Y(c),
             7 Pi_(11001) D Y(c) - Pi_(11001) D X(c) ).

The factor seven is meaningful only after the projection normalization
is joined to the source tensor convention. Before that join, determine
the relative coefficient from the full tensor Bianchi identity instead
of guessing from representation labels.

Four prerequisites before a GPU production launch:

1. Bind all degree-16 and degree-17 source bases, including multiplicities.
2. Certify actual X/Y embedding and projection maps, not just dimensions.
3. Fix their normalization against the raw gamma-matrix Bianchi equation.
4. Prove that all selected leading symbols and all required residual rows
   are represented. Record the precise p=0 jet degree and coefficient ring.

Then stream R on all 17 columns and maintain the kernel of the entire
span. Rank 17 excludes this bounded leading-symbol ansatz. A surviving
space is only a candidate requiring the momentum-dependent completion,
field-redefinition quotient, higher constraints and physical-content test.
Do not interpret zero torsion deformation as disappearance of ordinary
supergravity. Do not turn a failed identity for an unconstrained parent
into an exclusion of constructions imposing additional parent constraints.

## Reuse and stopping rule

The four X channels originate in scalar degree-16 blocks (20000), two
copies of (02000), and (10100). All thirteen Y contributors are recorded
in results/vector_parent_inventory_v1/level16_torsion_contributors.json.
Reuse these inputs and the existing gamma/hook machinery.

Stop at a certified residual kernel or a full-rank minor for this exact
ansatz. No automatic progression through arbitrarily higher derivative
orders. A momentum-dependent extension requires its own finite bound.
This gate can reject an unhelpful parent proposal; it does not itself
construct an invariant projector or settle scalar U reduction.

## Recovered implementation boundaries

The existing src/eleven_dimensional_relaxed_spinorial_cohomology.rs
already records these torsion sources, Bianchi targets and their
multiplicity-one incidences. It explicitly marks the relative tensor
coefficients, component differential and its kernel as unconstructed.
Do not recompute its representation counts as a new Bianchi result.

src/eleven_dimensional_source_fixed_curvature.rs already implements
irreducible_form_vector_hook and certificates for the 429 and 4290
Cartesian hook projectors. These are reusable target projections, not
the missing maps from repeated vector-parent source components.
Its source conventions differ from the Bianchi reference and need an
explicit normalization comparison rather than an assumed identification.

src/eleven_dimensional_spinorial_differential.rs implements the lowest
scalar tau-zero quotient and d_1 squared identity, not this full torsion
first-jet differential. That distinction remains important when selecting
inputs for the new bounded test.

## Source fixture recovery, 02:32 UTC

The historical pD16 job manifest identifies scalar highest-weight fixtures
for all17 contributing copies. The ten copies absent from the checked-in
level16 fixture directory were already present in the remote
pa_globality_level16_legacy_exact cache:02000 copies1..2,01002 copies1..5,
and20002 copies1..3. They do not need to be rebuilt merely because they
were not in the original data directory.

All17 fixture paths are now bound to fresh remote SHA256 values and
verified locally in
results/vector_parent_first_bianchi_preflight_v1/source_fixture_recovery.json.
Three historical exact-kernel payloads and their logs are recovered too.
This was file recovery, not new coefficient arithmetic or independent
revalidation of their historical highest-weight proofs. The vector
Clebsch maps, degree17 residual coverage and Bianchi normalization are
still missing. Existing scalar-to-spinor pD16 projectors do not substitute
for the new vector-parent target maps.

## Smaller first test identified after the component baseline

The existing GPU tensor inventory contains15 copies of(10003) and19
copies of(11001) in the degree17 vector parent. The contributor records
were extracted, without recomputing representations, into
vector_parent_first_bianchi_preflight_v1/level17_residual_contributors.json.
Thus an eventual complete reduced necessary-condition matrix has34 rows
and17 columns. Its entries, not its dimensions, remain uncomputed.

There is a simpler first block. Since(10003) is the Cartan product of
(10002) with the spinor(00001), its highest vector is the tensor product
of the two highest vectors. Under the canonical exterior coproduct and
its compact-invariant adjoint, the degree17 test can be represented by
wedging the highest spinor with each of the13 embedded Y highest vectors.
This avoids building an arbitrary degree17 projector basis just to test
that first block. All13 columns must be tested jointly. Source/target
pairings and the interpretation as the adjoint of the chosen derivative
map must be documented before any operator-level conclusion.

Rank13 would exclude all Y combinations in this leading ansatz, leaving
four X columns for the remaining condition. That X-only target(11001) is
also a Cartan product, of(11000) with the spinor. If Y survives, the mixed
X/Y condition still needs its non-Cartan coupling and the explicit
normalization join. No factor-seven convention is guessed.

This is a proposed smaller route to the same necessary test, not a new
rank result. The recovered generic pD16 projector engine has an extra
free spinor factor and a frozen unrelated target-plan hash. It must not
be relabelled as a vector-parent map. Any adaptation must remove that
factor, handle one-dimensional Cartan-product kernels and their negative
controls, and explicitly mark the missing Cartesian/Bianchi normalization.
