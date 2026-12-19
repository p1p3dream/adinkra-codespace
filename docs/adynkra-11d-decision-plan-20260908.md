## September 12 checkpoint: theta 25 sealed, theta 24 started

Thirty-nine suites pass the local audit. Theta 25 has a fixed
polynomial two-derivative fermionic comparison on all 3,226,288
constrained septuples. Its 11,711,425,440 independent coefficient checks,
full memcheck, full synccheck, independent L-action controls, and
byte-identical replays pass. The ordinary pair took 128.544 seconds.
See `adynkra-11d-theta25-two-derivative-fermion-20260912.md`.

Theta 24 has source dimension 10,518,300. Its exploratory inventory
finds 16 two-derivative four-form channels and 16 two-derivative Weyl
channels. The first compact four-form sample admits an exact fitted
formula; this is not yet a global identity. Test frozen coefficients
on independent samples and then complete constrained coverage. Do not
infer a uniform two-derivative theorem from the completed upper levels.
The all-level bound remains 2 through 16, with theta 24 through 14
unfinished. None of these comparison results establishes off-shell closure.

## September 12 checkpoint: theta 26 closed at two derivatives

Thirty-eight suites pass the local audit. The one-derivative theta-26
Weyl identity passes its full source check, input export, memory/race
checks, and byte-identical replays. Its two ordinary runs took 2.604
seconds combined. Together with suite 37, theta 26 is now complete at
two derivatives. See `adynkra-11d-theta26-dressed-weyl-20260912.md`.

The all-level bound remains **2 through 16**. Theta 25 through 14 are
still unfinished. The next theta-25 source has dimension 3,365,856.
Its exploratory character inventory reports 28 two-derivative channels,
12 in the 45,760-dimensional Cartan target sector. The first five raw
undressed seed formulas span only four sample directions, so their
failure is not a complete-class obstruction. Test two-derivative
combinations directly before expanding the undressed operator basis.

## September 12 checkpoint: two-derivative theta-26 four-form sealed

Thirty-seven suites pass the local audit. The two-derivative four-form
identity passes all 1,034,259,072 stored support coefficients, full
memcheck and racecheck, mutation controls, and byte-identical replays.
The two ordinary runs took 5.875 seconds combined. Instrumented
validation is substantially slower than the ordinary arithmetic run.
See `adynkra-11d-theta26-two-derivative-fourform-20260912.md`.

Two derivatives are minimal for this four-form block. The all-level
bound remains **2 through 16**. Theta-26 Weyl is the next unfinished
block. A one-derivative Weyl formula, if verified, can be multiplied by
one additional momentum to join the two-derivative construction.
The current Weyl probes are exploratory, not additional sealed suites.
This is an on-shell comparison construction, not an off-shell theorem.

## September 12 checkpoint: one derivative excluded at theta 26

The one-derivative four-form comparison has a complete obstruction in
its 3,003-dimensional target sector. That class has six channels; an
exact seven-by-seven augmented Gram minor is nonzero. Full memcheck,
racecheck, independent operator exports, and ordinary exact replays pass.
The local session audit now contains 36 suites. The final two ordinary
obstruction runs took 0.845 seconds combined, including host IO.

The global derivative bound is now **2 through 16**, not 1 through 16.
Successful one-derivative blocks through theta 27 remain valid, but no
further one-derivative target search is needed. The next experiment is
two derivatives at theta 26, starting with its four-form Cartan sector.
See `adynkra-11d-theta26-dressed-obstruction-20260912.md`.
This changes neither the physical quotient nor the off-shell boundary.

## September 12 checkpoint: one-derivative theta-27 fermionic extension sealed

The exact six-term ambient formula for `p tensor F_C` at theta 27 passes
all 101,572,240 stored constrained coefficients, full structural-support
checks, six term-removal controls, full memcheck/racecheck, and ordinary
byte-identical replays. The session audit now contains 34 suites.
See `adynkra-11d-theta27-dressed-fermion-20260912.md` for its normalization.

The undifferentiated theta-27 and theta-28 obstructions remain valid.
One derivative now works through theta 27. The remaining potentially
nonzero levels are theta 26 through 14. This is not a runtime estimate
or a claim that one derivative will suffice globally.

The next exploratory inventory has source dimension 906,192 at theta 26:
nine differentiated four-form channels and seven differentiated Weyl
channels. Test those finite spans, starting with the smaller four-form
coefficient problem, without expanding an excluded undressed parent class.
The finite all-level derivative bound remains 1 through 16.

# 11D reduction decision plan

## Objective and success conditions

The program must end in a mathematical statement, not an accumulation of completed runs. The two useful intermediate endpoints are:

1. An explicit local parent-to-physical construction, with supersymmetry compatibility, gauge maps, and a justified identification of the physical object.
2. A completeness-backed no-go for a precisely specified parent and morphism category.

Neither endpoint automatically establishes the full irreducibility claim. A construction still needs the appropriate irreducibility analysis on the constrained/gauge object. A parent-specific no-go still leaves other parents open. The allowed ring, locality, source constraints, gauge equivalences, and meaning of irreducibility must accompany every claim.

## Completed decisions

### September 12 current checkpoint: theta-27 undressed class excluded

Thirty-three suites pass the current audit. The complete four-dimensional
undressed theta-27 fermionic operator space cannot reproduce the target:
its constrained rank is four, and appending the physical target gives
rank five. An exact Gram minor is nonzero modulo 1000000007; the matching
solvable-target control remains rank four.

This does not exclude the current one-derivative target. Its exploratory
character inventory has fourteen channels. Next: construct a complete
span for that bounded class, then stream exact residuals or obtain a
compact exclusion minor. Do not keep testing undressed candidates.

See `adynkra-11d-theta27-ambient-obstruction-20260912.md`.


### September 12 current checkpoint: theta-28 bosonic blocks completed

Thirty-one suites pass the current audit. The Weyl-curvature block now has
an undifferentiated ambient extension, with a frozen two-term formula
and complete source join. The initial projected pair was dependent;
a squared contracted three-form bilinear supplied the missing direction.
The undifferentiated four-form no-go remains unchanged.

For the derivative target p tensor F_C, theta levels 30, 29, and 28 are
now covered. Next: the theta-27 fermionic block. Its curvature action
uses R and p tensor G, both now explicitly available. Inventory the
finite operator space, then test the complete candidate span. Do not
assume that simply antisymmetrizing the preceding maps will work.

See `adynkra-11d-theta28-weyl-extension-20260912.md`.


### September 12 current checkpoint: derivative-dressed four-form constructed

Thirty suites pass the current audit. The undifferentiated theta-28 map
remains excluded, but its first covariant derivative now has an explicit
ambient degree-two operator. The frozen three-term formula passes the
complete constrained join, with all structural zeros accounted for and
three detected coefficient mutations. Thus the minimal dressing degree
for this four-form block is exactly one.

This is an explicit target change, not a contradiction of the fixed-map
obstruction. The physical quotient is unchanged on nonzero null momentum.
A factored all-level construction at dressing degree sixteen gives a
proved stopping bound for attempts to minimize the derivative cost.

Next bounded step: inventory and test the theta-28 Weyl-curvature block
at dressing degree one. Do not claim the full map from one successful
sector. See `adynkra-11d-theta28-dressed-fourform-20260912.md` and
`adynkra-11d-covariant-derivative-dressing-contract-20260912.md`.


### September 12 current checkpoint: fixed ambient extension ruled out

Twenty-eight suites pass the current audit. The theta-28 four-form
operator space is exactly one dimensional, and the complete 8,309,400-entry
restriction test produces a directly replayed nonzero minor of -12.
Therefore the fixed constrained scalar comparison has no polynomial
ambient extension, even allowing noncovariant matrices or derivative
mixing. Stop its later-theta extension search.

See `adynkra-11d-theta28-ambient-obstruction-20260912.md`.
The successful theta-29 block and constrained comparison remain valid.
The older theta-29 checkpoint below is historical, not the current task.

The physical quotient has a precise global endpoint:
`End_A(im F_C)=R`, with no proper torsion-saturated invariant submodule.
Literal polynomial-module simplicity is neither proved nor possible:
central momentum ideals give proper invariant submodules. The saturated
physical curvature module differs from the image, if at all, by an
origin-supported cokernel annihilated by m^172. See
`adynkra-11d-physical-quotient-global-scope-20260912.md`.
This exponent is not a generator-degree or regularity cutoff.

Closed searches: polynomial projectors on raw U, a supersymmetry section
of this scalar quotient, and ambient extension of this fixed comparison.
Do not spend more GPU time on them. Remaining useful routes require a
specified change of category or a concrete zero-momentum/free-gauge task.


### September 12 current checkpoint: theta-29 ambient curvature extension

Twenty-six suites pass the current local audit. The theta-29 fermionic
curvature block now has an explicit ambient polynomial extension:
`Pi_2(slash(p)Y)/70 + 5 i_p Pi_3(Z)`. The full 6,758,400-entry constrained
source join passes with frozen integer coefficients and detected mutations.
The one-channel guess failed; the second contribution was essential.

Together with the immediate theta-30 four-form block, this begins a
practical ambient scalar operator, rather than an expansion of the huge
formal gauge presentation. The source comparison has support only at
theta levels 14 through 30. Next: the theta-28 bosonic block, keeping the
full-source and covariance proof requirements.

See `adynkra-11d-theta29-curvature-extension-20260912.md`. This is not yet
the complete ambient operator, and no unconstrained off-shell closure or
superfield decomposition is claimed.


### September 12 current checkpoint: gauge benchmark and sharper bounds

Twenty-five suites pass the local audit. The new small Clifford/exterior
benchmark recovers the complete fourteen-dimensional gauge kernel,
detects a removed generator, and distinguishes an active-complement
section from a forbidden full supersymmetry section.

Using the mass-shell quadric relation sharpens the current source bound
to 152 and gauge-image bound to 652. Ten charts suffice, with 9,920
factored A-module gauge generators before saturation. This refinement
is an explicit monic normal-form proof, not another GPU enumeration.
See `adynkra-11d-quadric-saturation-refinement-20260912.md`.

The constrained gauge-parameter realization is exact in its stated
category. A practical unrestricted gauge-parameter presentation, an
ambient scalar curvature matrix, and off-shell decomposition remain
separate obligations. Do not equate this on-shell construction with
Gates's full superfield decomposition problem.


### September 12 explicit gauge image and finite constrained presentation

Twenty-four suites pass the current local audit. A covariant dual and
Clifford-trace section now give an explicit polynomial gauge image H with
10,416 factored A-module generators and `ker F_C=(H : m^716)`. An explicit
finite constrained gauge-parameter module realizes that entire kernel,
with supersymmetry-compatible projection K_src and strict F_C K_src=0.

See `adynkra-11d-scalar-gauge-saturation-presentation-20260912.md`. This is
not a claim that saturated free gauge generators, a minimal resolution,
or the enormous scalar component matrices were computed. The source and
gauge constraints are part of the stated category. The new GPU receipt
checks the covariant dual's full quadratic normalization on all eleven
charts; the general gauge formulas are an accompanying algebraic proof.

Next validation: recover a complete kernel in a small Clifford/exterior
benchmark, including the difference between an active-complement section
and a genuinely supersymmetry-equivariant section. Do not instantiate the
huge scalar matrix merely to validate a trace identity proved structurally.


### September 12 finite scalar saturation and global curvature descent

The current index contains twenty-three audited suites. The new exterior
homotopy proves the explicit bound `C=(J^2 : m^166)` for the fifteen-fold
constrained scalar source on the mass-shell cone. This is a source-specific
saturation bound, not a universal parent regularity certificate.

The consolidated scalar-curvature descent proof constructs the algebraic
physical comparison on the punctured cone and its unique extension to C,
with finite denominator-cleared numerator formulas. See
`adynkra-11d-scalar-source-saturation-bound-20260912.md` and
`adynkra-11d-scalar-curvature-descent-proof-20260912.md`.

There is also an important stopping result: the layer section cannot lift
to a supersymmetry-equivariant section into C. Every map from the physical
module to C lands in radical degree sixteen, which the comparison kills.
The result is an irreducible quotient of a nonsplit source, not a direct
summand of the intact scalar superfield. Do not launch a lifted-projector
search for this quotient.

The remaining concrete on-shell obligation is a polynomial gauge-generator
presentation, not existence of the comparison as a module morphism. The
ambient polynomial-matrix extension and off-shell decomposition problems
remain separate and open.


### September 12 polynomial descendant chain and the scalar-source boundary

Twenty-two suites now pass the local audit. The component-to-curvature
chain identity is polynomial at arbitrary momentum. The three-form seed,
its gravitino descendant, and its graviton descendant have polynomial
representatives and explicit field-level gauge corrections. Constant right
inverses establish the full 1408 and 1144 parameter images, not just
favourable null-fibre ranks.

See the polynomial curvature, gravitino, and graviton proof documents dated
September 12. The graviton suite uses a profiled int8 tensor-core kernel,
with bounded exact int32 products and int64 reconstruction. All mathematical
receipts remain unchanged after optimization.

The next obligation is scalar-source descent, not more projector inventory.
`adynkra-11d-scalar-source-descent-worknote-20260912.md` distinguishes the
radical-pair image J^2, the saturated fifteen-fold constraint module, and
the full unconstrained scalar module. Local maps on redundant parameter
superfields do not automatically extend to polynomial matrices on the
entire scalar superfield. The full scalar gauge presentation remains open.


### September 12 constrained scalar-source comparison, validated

The next route is now concrete: in the scalar regular module at nonzero null
momentum, use the radical layer `J^2/J^3`. Its multiplicity tensor
`Lambda^2 R = 36+84` pairs with the physical three-form 84. The resulting
factorized comparison has an explicit right inverse and gauge image
`im(I-LP)=ker(P)`. Initial unsealed GPU runs found cumulative image ranks
84, 212, 256 at three primes, with zero Spin(9) and radical-action residuals.

Final sanitizer and replay receipts for the scalar comparison, full physical
Spin(9) covariance, and chiral boundary control have been retrieved and audited.
The subsequent polynomial seed certificate has also passed, bringing the
current local index to nineteen suites. Scoped racechecks retain their
declared scopes; they are not relabeled as full-kernel race instrumentation.

See `adynkra-11d-scalar-null-comparison-proof-20260912.md`. Even with sealed receipts,
this identifies an irreducible physical quotient of a constrained source,
not the intact scalar superfield or an off-shell formulation. The next
obligation is an explicit spacetime-local source and gauge presentation.

A polynomial radical presentation and polynomial four-form seed
potential are now written down in
`adynkra-11d-polynomial-null-seed-contract-20260912.md`. A complete quadratic
coefficient check in `cuda/scalar_null_covariant_seed.cu` passed all
10,802,880 coefficients, with the wrong-sign mutation detected. This closes
the seed-potential locality identity, not the full scalar comparison or
its gauge resolution.

### September 12 generic fixed-target stopping theorem

A target-side certificate now closes the full polynomial-local strict-parent
class with the unextended component target, independently of source inventory
or derivative degree. At timelike momentum, the first 16 diagonal SUSY defects
have full column rank 320. Thus any strict off-shell parent has zero fermionic
quotient image; a verified injective boson-to-fermion arrow then forces its
bosonic quotient image to vanish as well. The nonzero minor gives an open-set
argument, so no guessed grading cutoff is needed.

See `adynkra-11d-generic-parent-obstruction-worknote-20260911.md` for the exact
hypotheses, curvature-contract binding, and excluded overclaims. This is not
physical irreducibility or a no-go for auxiliary targets or constrained sources.
Do not keep expanding the unchanged strict-target parent inventory.

The finite-presentation method has also been checked in one physical block:
the Lorentz-covariant polynomial vector-spinor gauge-quotient algebra is free
of rank four over k[s], with a complete multiplication presentation. See
`adynkra-11d-vector-spinor-finite-algebra-20260911.md`. Its Euler-output quotient
is not the physical null Euler target: quotienting the output loses 32
constraints. This small-block presentation does not complete the parent module.


### September 11 shared Euler-factor identity

The 26-parameter constant covariant Euler-factor solve now has an explicit
rational witness. Full timelike and null quotient checks each give zero
residual in all 104,857,600 ordered-pair fermion entries. The null check imports
the timelike coefficients without refitting. A deliberate coefficient mutation
is detected. This is a shared factor of the old closure defect through the
Euler equations, not a set of auxiliary fields with a closed algebra.

See `adynkra-11d-euler-factor-identity-20260911.md`. The canonical 14-parameter symmetric-charge factor is now unique. Next test any proposed completion's
mixed and auxiliary closure blocks. Do not mistake Fierz-equivalent coefficient
choices for distinct auxiliary constructions.


### September 11 auxiliary-image decision

The 429/4290 zero-derivative injections cannot cancel the full old fermionic
closure defect with unchanged old-to-old laws. The exact witness is
`W L_0=0` but `W D_0!=0`, with rank(W D_0)=16, where
`W=slash(p) Gamma dot psi` on the canonical gauge quotient. The 320-dimensional
gamma-traceless Lorentz module reaches only 304 dimensions of that quotient;
it is not the same as the full 320-dimensional gauge quotient at null momentum.

The first S tensor 1760 descendants contain no pure forms and hence no route
to the missing spinor trace through a zero-derivative injection. A spinor-32
auxiliary route supplies those forms. A two-form injection reaches the missing
16 directions at the tested active charge, but shared coupling equations remain.
The next bounded target is the first-order Euler-factor coupling problem,
including the spinor trace, not another hook-only image census.

See `adynkra-11d-gamma-trace-auxiliary-obstruction-20260911.md`. No unaffected
frozen-parent exclusion is weakened by this distinction, and FK remains strict.

### September 11 physical closure and auxiliary correction maps

The old light-cone implementation already contained all 32 physical supercharge
maps. They have now been replayed on the GPU in the pinned component basis:
all 528 charge pairs close, with zero residuals in both parity sectors.
The rank-16 translation form and 256-state fiber recover the known fixed-
momentum Clifford-module irreducibility. This is not off-shell irreducibility.

Before imposing equations, the gauge quotient has dimensions 175|320. Exact
joined maps show a 192-rank fermionic closure defect and 47 bosonic preservation
conditions, recovering precisely the physical 128|128 subspace. For unchanged
old-to-old maps, a diagonal defect gives a lower bound of 145 added bosonic
gauge-quotient coordinates. A fermionic 1760 channel alone cannot repair it.

The next derivative S tensor 1760 has ten multiplicity-one Lorentz summands.
Explicit, nonzero tensor maps to 429 and 4290 now have certified trace/hook
identities. Test whether their allowed couplings reach the old closure defects
before constructing a larger auxiliary tower.

See `adynkra-11d-physical-closure-and-auxiliary-defect-20260911.md` and
`adynkra-11d-1760-bosonic-channel-maps-20260911.md`. Older statements below about
missing physical reverse arrows are superseded by this replay.

### September 11 fixed-weight h/psi branch closure

The new null-image argument covers all 132 graviton-parent coefficients in the
frozen direct-spinor inventory at engineering weight 17. The h/psi equation
forces 60 leading coefficients to zero; 64 dimensions have zero null curvature;
the remaining at-most-eight combinations have transverse-scalar curvature only.
They cannot furnish the 44 transverse-traceless null graviton polarizations.

This is a scoped obstruction to a physically faithful section with the declared
target fermion content, not an irreducibility theorem or an arbitrary-parent
no-go. Do not continue enlarging momentum order within this fixed-weight class
as if it could recover the missing spin-two image. The next useful test changes
the target/source assumptions or attacks decomposition directly.

Proof and exact device controls:
`adynkra-11d-fixed-weight-null-bounds-20260911.md`.
Receipts: `results/ph_null_bound_v1/`, `results/ph_leading_bound_v1/`,
`results/ph_null_remainder_v1/`.

The older q2-specific next actions below are retained as history and superseded
for the purpose of finding a physically faithful section in this class.

The first extension test is also complete: an exact Lorentz projector isolates
the 1760 component of `S tensor h_65 = 320 + 1760`. Its weight bounds reach the
previously forbidden rows. This does not yet supply supersymmetry closure or a
valid auxiliary-field formulation. Its pinned physical-basis join is now complete,
including all 4,460,544 projector entries. The constrained next-arrow test and
actual Q_hpsi export normalization remain, described in
`adynkra-11d-1760-target-extension-20260911.md`.

### September 11 direct splitting and positive controls

The raw scalar-superfield projector question is resolved in two different rings:

- Over polynomial-local operators, the zero-momentum regular exterior-algebra
  fiber proves indecomposability, even allowing arbitrary theta-degree mixing.
- After inverting q=p squared, the fully antisymmetrized 32-superderivative volume
  gives `P_plus/minus=(1 +/- Omega/q^8)/2`. These are nontrivial SUSY-invariant
  rational projectors. Their top-to-bottom matrix element has a genuine pole,
  so this does not supply a massless projector or identify a supergravity piece.

The 4D scalar benchmark recovers the known 4+4+8 generic splitting and retains
the chiral submodule at null momentum, where its rational projector is singular.
The linearized conformal-supergravity benchmark verifies strict FK=0, chirality,
and SUSY compatibility with gauge/curvature ranks 48+16 at three nonzero momenta.
It does not include the Poincare compensator action.

A separate 256-state Cl16 positive control now spans the full 65,536-dimensional
matrix algebra and hence proves its own irreducibility. Its Spin(9) Cartan
characters match 44+84|128. This is not yet an intertwiner to the component
Euler-kernel/gauge quotient. That map, rather than another raw-projector census,
is the next useful physical comparison obligation.

The first concrete part of that comparison is now exported: a 583-by-256
physical representative matrix at the pinned null momentum and the normalized
gravitino-to-metric arrow, with all 270,336 entries checked modulo an explicit
diffeomorphism. The reverse fermion arrows and A-from-psi normalization still
need construction before a full Cl16 intertwiner or closure claim. See
`adynkra-11d-null-physical-graviton-arrow-20260911.md`.

Proofs: `adynkra-11d-local-versus-rational-splitting-20260911.md` and
`adynkra-11d-massless-positive-control-20260911.md`.

- The recorded PA15 span cannot furnish the global all-spinor source-D zero route. The retained minors were independently replayed in Rust.
- The same span cannot satisfy the relaxed degree-16 Eq.3.1g target-image condition, even with arbitrary curl coordinates on each of eight tested intervals. The Rust image-obstruction rank is 15 at all three primes.
- Under the stated flat polynomial-local assumptions, the intact unconstrained scalar superfield has no nontrivial supersymmetry-commuting projector. A repeated-Lorentz-block projector search on that raw object is not the next experiment.

Do not spend further work reproducing these conclusions. The degree-17/q2 question is different and remains open.

## Workstream 1: the actual coupled q2 condition

### September 10 grade correction

The initial `F(D P2 - Q P1)` proposal is superseded. q is momentum order in
`p^q D^(w-2q) Psi`, not a consecutive chain-arrow index. Matching the physical
graviton row requires

\[
F_h(D_+P_h^{(2)}+D_-P_h^{(1)}-Q_{h\psi}P_\psi^{(2)}).
\]

These are 24+14+109=147 coefficient columns at output bidegree p^4 D^14,
before any additional physical sections are included. Summing the q1 and q2
inventories into 404 columns did not establish the correct differential.

The repaired q1 Ppsi57 export remains a valid bounded operand for the
preceding grade. Its 56 degree-16 intervals are not q2 degree-14 coverage.
Historical route-readiness labels must be retyped before reuse.

See `adynkra-11d-q2-graviton-row-contract-20260910.md` for the corrected
contract and `adynkra-11d-ph24-degree-correction-20260910.md` for current work.

### September 11 result and next decision

The Ph24 question is now settled for the declared q2 h/psi sector. Three
highest-weight minors give an exact rank-20 restriction. Source-weight
bounds prove that all q1 Ph torsion and q2 Ppsi columns vanish on the chosen
rows, so all 20 nongauge Ph q2 coefficients are forced to zero. Four Ph
channels remain curvature-zero at null momentum.

This is a triangular certificate, not a full differential expansion. See
`adynkra-11d-ph24-triangular-minor-20260910.md` for the adjoint convention,
weight argument, exact scope, and the unexpanded lower-triangular blocks.

Do not now build the missing 109-column machinery solely to settle these
same 20 constraints. First audit the intended physical construction against
this result: which other momentum grades or extra physical sections could
supply the required graviton curvature? Keep any such extension explicit.
Then apply the same small-witness strategy to the next genuinely unresolved
sector, rather than enlarging infrastructure without a new proof target.

**Decision gate:** this excludes nongauge q2 Ph in the specified 147-parameter
sector, not every parent or momentum grade, and not physical irreducibility.

## Workstream 2: finite completeness for the fixed parent

The current fixed engineering weights already imply momentum bounds `(8,8,8,9)`. More grading levels are not the missing theorem at those weights.

The stronger all-weight organization is the finite covariant presentation over \(k[s]\), \(s=p^2\). For a fixed source and target, retain the finite harmonic generators, all their multiplicities, and polynomial scalar coefficients. The derived primitive harmonic upper bounds for the four direct-spinor target blocks are `(10,10,9,10)`. These bound generators, not total derivative order.

The next proof obligation is faithful reconstruction and composition in one manageable physical block. Only after that check should the representation be used to replace a multivariable calculation. Over the resulting polynomial presentations, compute kernels and relations with certificates that cover all polynomial coefficients, rather than guess a stopping grade.

**Decision gate:** a complete operator census plus actual relation maps can support a fixed-parent theorem. A list of multiplicities, a rational-function kernel after dividing by momentum, or a finite set of specializations cannot.

## Workstream 3: physical construction and irreducibility

For a surviving candidate, construct the prepotential map and source gauge structure, verify the relevant strict curvature and supersymmetry identities, and identify the constrained/gauge physical object. Keep curvature, Euler equations, and source differentials distinct.

Study invariant subobjects or nonsplit extensions in the declared category. Do not infer physical irreducibility from the absence of a raw local projector or from repeated Lorentz labels. A comparison with a known supergravity resolution must supply actual comparison maps and local representatives, not just matching field characters.

**Decision gate:** report a construction only with its defining maps. Report irreducibility only after an appropriate invariant-subobject argument for the physical object and the chosen category.

## Workstream 4: extensions only when justified

If the fixed parent is excluded, extract the first unresolved obstruction's representation, degree, and representative. A proposed compensator or enlarged parent must supply an actual map that can cancel it. A character occurrence alone is insufficient.

For each extension, state what changes in the old proof: source category, target image, constraints, gauge equivalence, locality, or derivative structure. Preserve all unaffected exclusions. Do not restart the entire infrastructure merely because an additional representation is available.

## Operating rules

1. Every run names the mathematical question it can settle and the largest claim its outputs support.
2. Tests track coefficient combinations, not only individual basis vectors.
3. Rejection may terminate at a certified full-column-rank witness; survival requires complete declared coverage.
4. Dependency receipts are not coefficient matrices. Later bounded results do not automatically make a global route ready.
5. Current coefficient kernels use CUDA under the GPU-first execution requirement. CPU work is restricted to orchestration, metadata, integrity checks and I/O. Existing unrelated jobs remain untouched.
6. Progress is measured by resolved proof obligations: typed coupled block, exact obstruction, complete presentation, physical comparison map. Runtime batches are supporting work, not the milestone.

## Evidence inspected

Local paths below are relative to `/Users/brandon/code/adinkra-codespace-gpu-f-descent` unless noted otherwise.

- `results/adynkra_11d_common_parent_q2_coupled_259_readiness_gpu_v2.json`: candidate counts and missing coupled rows.
- `results/q2_stage/q2_post_f_operator_dependency_v4.bin.json`: later route status; two routes recorded globally ready, zero complete coupled q2 rows in that snapshot.
- `results/universal_covariant_inventory/direct_spinor_graded_chain_presentation_v2.json`: authoritative ambient differential versus unproved physical source gauge quotient.
- `results/adynkra_11d_common_parent_q2_dependency_manifest_v1.json`: necessary-screen logic and explicit statement that a source homotopy is not required for that screen. Its early readiness flags are superseded where later evidence exists.
- `results/adynkra_11d_common_parent_q1_pa_degree17_exact_image_kernel_gpu_v2.json`: complete bounded degree-17 result.
- Current repository: `docs/adynkra-11d-pa15-global-zero-exclusion-20260908.md` and `docs/adynkra-11d-pa15-degree16-image-obstruction-20260908.md`: completed PA15 decisions.

These are inspected artifact states, not live job-status assertions.
