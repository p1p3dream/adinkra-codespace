# Technical roadmap for local off-shell 11D supergravity

**Version:** 1.0  
**Date:** 2026-10-27  
**Status:** Gated research and implementation design

## 1. Executive summary

The primary calculation is a strictification problem: replace the known component closure identity containing an Euler term by a local enlarged field/gauge system whose algebra closes without that term. A successful closure certificate must subsequently pass an invariant-action, auxiliary-elimination, and physical-spectrum test. A parent-superfield realization is an additional comparison theorem, not an inference from matching Lorentz representations.

Existing full polynomial component witnesses are the starting point. New work should present their non-gauge defect, determine admissible auxiliary architectures, eliminate impossible families with exact witnesses, and solve all surviving closure blocks. The on-shell selector's origin extension is a separate, bounded lane.

This is not a complete algorithm for all possible off-shell formulations. Exhaustiveness is claimed only inside each explicitly finite candidate family. Research blockers are named rather than replaced by guessed relations or increased compute.

## 2. Goals, assumptions, and excluded shortcuts

### 2.1 Primary construction category

- Linearization around flat 11D spacetime, translation-invariant finite-order local operators.
- Full 32-generator supertranslation action; local gauge compensation is allowed.
- Finite component field/gauge modules for the initial route. An infinite tower is a separate category requiring its own control theorem.
- Lorentz covariance and a verified Majorana real structure.
- Polynomial momentum dependence, no inverse momentum components or inverse `p^2` in the final construction.
- Kinematic constraints permitted only with explicit module presentations and a demonstration that they do not secretly enforce dynamics.
- No central-charge extension unless explicitly approved as a changed physical target.

Let `S=k[p_0,...,p_10]`, with `k=Q` in a real convention or `Q(i)` where the pinned Fourier phases require it. Complexification is allowed for representation-theory proofs; conversion to the declared real structure is mandatory. The null-cone lane uses `A=S/(s)`, `s=eta^{ab}p_a p_b`. Never silently interchange these rings.

### 2.2 Victory conditions

1. All supercharges descend to the declared field/gauge module.
2. Their anticommutators equal translations there as polynomial identities, without Euler equations.
3. A gauge- and supersymmetry-invariant quadratic action exists.
4. Auxiliary elimination is local under the declared auxiliary contract; extra propagating sectors are absent.
5. The reduced dynamics and physical on-shell content agree with linearized 11D supergravity.
6. For the scalar route, explicit local maps implement the parent realization and its gauge equivalence.

Do not impose irreducibility before constructing the correct physical system. Indecomposability, generic Clifford irreducibility, polynomial simplicity, and physical irreducibility are distinct questions.

## 3. Correct module formulation

### 3.1 Raw fields and constraints

Start with finite free graded modules and maps

```text
P --G--> V --T--> W,       T G = 0.
U = ker(T) / im(G).
```

The original component potential module has `66+165=231` bosons and `11*32=352` fermions. Its gauge parameters have dimensions `11+55+32=98`. Three-form gauge reducibility has the usual lower-form maps. The nonzero-momentum component gauge rank is 88 in the established null calculation; this leaves `175|320` quotient coordinates there. Generic ranks must be certified in the selected presentation, not inherited from that one fiber.

Use the exact existing gauge formulas and normalization, schematically

```text
delta h_ab = p_a xi_b + p_b xi_a
delta A_abc = (p wedge Lambda)_abc
delta psi_a = p_a epsilon.
```

Do not confuse this 352-dimensional unconstrained vector-spinor potential with the unrelated 320-dimensional gamma-traceless semi-prepotential. The 320 component quotient dimension at a chosen momentum does not identify their modules.

### 3.2 Preferred finite presentation

An ambient identity `C=G H+J T` is sufficient for closure, but may be unnecessarily restrictive: maps defined on `ker T` need not extend to the ambient free module with the chosen bounds. Avoid false negatives by constructing a presentation of U directly.

1. Compute generators `Z:F0 -> V` of `ker T` with certified completeness.
2. Compute generators `R_Z:Frel -> F0` of `ker Z`.
3. Lift `G=Z gamma`; export the exact lift. Failure to find it is a failed input if `TG=0` and Z is complete.
4. Set `R=[R_Z,gamma]`. Then `U=coker R`.
5. Export relations among R if later calculations need them; a finite presentation does not imply a finite free resolution over every coefficient ring.

Lift each supercharge to `D_alpha:F0->F0`. Require

```text
D_alpha R = R B_alpha
{D_alpha,D_beta} - t_alpha_beta(p) I = R H_alpha_beta
```

where `t=2B(p)` in the selected convention. The first equation proves relation preservation; the second proves strict closure on U. The witnesses live in finite free modules, so the identities are directly checkable. The same construction applies to a gauge quotient of constrained auxiliaries.

For a fixed proposed D, checking only whether `D R` reduces to zero under a complete relation Groebner basis is enough to discover a witness; export its explicit R-coefficients for independent verification. Checking only a localized relation module is not enough.

### 3.3 Dynamical constraints and generic support

Keep Euler maps E outside R unless the packet is explicitly on-shell. If E disappears because its rows were inserted into T or R, the closure proof is on-shell regardless of naming. Record generic rank, annihilator/support diagnostics, and comparison with the unrestricted component potentials. Full generic support is necessary for the intended off-shell field content but does not alone prove absence of hidden differential restrictions.

## 4. Stage A: baseline and generic feasibility

### A1. Convention and provenance audit

Bind gamma matrices, C, metric signature, spinor index variance, Fourier phases, weighted antisymmetrization, tensor flattening, parity, and normalization of each BF/FB block. Legacy data stores `six_FB=6 FB`; restore this scale before comparing unscaled identities. Separate physical dimensions from padding.

For every imported result, verify input/output hashes, payload length, magic, endianness, statistics layout, denominator factors, and declared coefficient coverage. Historical sources may be dirty or untracked; hash their bytes rather than assuming HEAD identifies them. Do not overwrite them.

### A2. Generic Clifford feasibility

For a candidate with finite-dimensional nonzero generic field/gauge fiber and strict action, the nondegenerate 32-by-32 translation bilinear yields a `Cl_32(C)` action. Since `Cl_32(C)=Mat_65536(C)`, the total generic dimension is a multiple of 65,536. An invertible odd generator equates the boson and fermion dimensions; each is a multiple of 32,768.

This is a derived necessary condition, to be independently audited in P03. It does not apply unchanged to only four charges, an on-shell null fiber with rank-16 bilinear, an infinite-dimensional fiber, or a higher/homotopy action without strict quotient closure. A dimension-zero generic quotient would evade the count but not realize the required off-shell field content.

Compute generic rank using exact polynomial minors and a matching upper bound, or certified fraction-field elimination. Fraction-field coordinates are allowed for this diagnostic only. Record every denominator so they cannot become local field redefinitions later.

Test controls: a rank-16 null Clifford action has minimal total dimension 256; a nondegenerate four-charge action has minimal total dimension 4. Reproduce these smaller controls before enforcing the 32-charge count.

### A3. Route selection

- **Component auxiliary route:** defect-driven, explicit gauge quotient, full S-ring closure.
- **Constrained scalar route:** retain the existing positive source lifts, but derive the actual S-ring image/quotient and compare to the component defect.
- **320 geometry route:** first resolve physical A3 normalization, complete F, and actual K. No quotient solve before these maps exist.
- **Derived/pure-spinor route:** use to organize obstruction and homotopy data, not to label ghosts, antifields, or resolution generators as ordinary auxiliaries.
- **Partial-supersymmetry route:** positive control or separately approved target, never credited as 32-charge success.

Exclude raw unrestricted-scalar local projector searches and finite unconstrained resolutions already covered by the existing scoped theorems. A proposed exception must identify which hypothesis changes.

## 5. Stage B: import and present the polynomial defect

### B1. Recover the existing identities

The existing component report defines

```text
C_B = 6({Q_a,Q_b}_B - 2 B_ab(p) I)
C_F = 6({Q_a,Q_b}_F - 2 B_ab(p) I).
```

It exports a bosonic gauge lift and fermionic witnesses satisfying

```text
9 C_F(p) = G_psi(p) H9_ab + J9_ab E_psi(p).
```

Thus the unscaled fermionic defect has gauge witness `H9/54` and Euler witness `J9/54`. Import the actual array conventions and confirm the equation; do not derive denominator factors from prose alone. Bosonic metric and form lifts have separate stored denominators.

The existing nominal coverage counts are 309,920,688 bosonic residual coefficients, 719,634,432 fermionic closure coefficients, and 2,725,888 fermion inverse coefficients. Bind these to actual dimensions and loops. The runner's `prototype_only` flag remains meaningful even when every coefficient check passed.

### B2. Build a portable witness verifier

Stream by charge pair, momentum monomial, input sector, and output sector. Reconstruct products using independent exact arithmetic, remove the gauge contribution, and compare to the exported Euler factor. Include wrong-sign, omitted-column, incorrect-denominator, and padding mutations.

Do not rerun the historical device kernel merely to read its result. A full independent CPU replay can be expensive; start with convention and small-block tests, estimate the full cost, and schedule it separately.

### B3. Define the obstruction class correctly

The defect is a class of relation-preserving endomorphisms modulo maps whose image lies in the gauge/relation submodule. Computing only the image of C in V loses its input dependence and can falsely suggest a factorization. Compute a presentation for the relevant Hom/endomorphism module, or use a complete bounded coefficient-space quotient with all input indices retained.

For the initial no-constraint component case, flatten each homogeneous operator into `(charge pair, output index, input index, momentum exponent)` coordinates. Generate all gauge-valued operators at the allowed degree, preserving their input dependence, and compute the quotient residual. Export reduction matrices and a left-null witness for each residual claimed independent.

If full polynomial Hom-module computation is too large, declare the exact engineering-degree sector under study. It is legitimate to get a complete finite answer there, but not to claim the entire module has been presented.

### B4. Lorentz decomposition and syzygies

Treat the charge-pair indices covariantly: `Sym^2(S_32)` decomposes into the vector, two-form, and five-form channels of dimensions `11+55+462=528`. Verify the chosen C/Gamma bilinear symmetry and basis completeness rather than assuming printed conventions.

For each homogeneous defect sector:

1. Construct simultaneous highest-weight equations in the output/input/charge/momentum tensor product.
2. Solve raising-operator kernels weight by weight.
3. Generate descendants and certify the span and multiplicity count.
4. Compute gauge-valued subspaces in the same coordinates and quotient exactly.
5. Compute first syzygies among the resulting defect generators.
6. Export the conversion between full coefficient blocks and reduced multiplicity blocks.

A scalar commutant is not the output of this task. The output is the list of independent defect classes, their degrees, representation multiplicities, and relations.

## 6. Stage C: complete candidate architectures

### C1. Finite family contract

Each family declares:

- Bosonic and fermionic representations, multiplicities, and engineering weights.
- Gauge parameter and gauge-for-gauge representations.
- Constraints and their complete presentation, if any.
- Maximum derivative order per map, not an informal global guess.
- Fixed or variable old-old transformation laws.
- Fixed or variable gauge maps and constraints.
- Coefficient field and allowed local field redefinitions.
- Which previously failed premise is changed.

The first families should be selected from defect factorizations, known source embeddings, and the generic size filter. No currently named 991/1408/1760 channel is assumed to be a complete 32-charge auxiliary sector.

### C2. Enumerate intertwiners without missing copies

For a component transformation `Q_alpha phi_i`, enumerate terms with fields `phi_j` and d derivatives satisfying `weight(phi_j)+2d=weight(phi_i)+1`, with `weight(p)=2`, `weight(Q)=1`. This convention concerns component transformation formulas; dual module-generator matrices must explicitly transpose their domain/codomain interpretation rather than silently reuse the weight equation.

Compute the invariant tensors in the corresponding product of the spinor parameter, source/target representations, and `Sym^d(V_11)`. The implementation must bind whether field components or dual generators are used before constructing Hom spaces. Use highest-weight kernels and independent character multiplicities as mutual checks. Trace, gamma-trace, and Young symmetries belong in the bases, not in later ad hoc deletions.

Represent each map as a coefficient vector over these complete intertwiners. Gamma-word canonicalization uses ordered antisymmetric words, with all metric contractions retained. Products of up to 11 distinct vector gammas can be dualized only after the volume orientation and phase are pinned. Do not discard a channel because it was absent in a selected weight slice.

### C3. Parameter redundancies

Separate gauge-valued additions to Q, changes of auxiliary basis, and changes of representatives. Quotient only by invertible local transformations. A polynomial square matrix is an allowed globally invertible redefinition only with polynomial inverse, equivalently unit determinant over the polynomial ring. Generic invertibility is insufficient.

Gauge-fixing a nonzero coupling divides parameter space into branches. Preserve the vanishing branch or prove it incompatible with the contract. Do not normalize a coupling to one and then claim all solutions were searched.

### C4. Cheap screens

Apply in order:

1. Generic rank/divisibility and parity balance.
2. Weight and tensor-product compatibility.
3. Gauge/constraint descent.
4. Single-charge and small mixed-charge necessary conditions.
5. Rank-factorization bounds on required bosonic/fermionic paths.
6. Kernel restrictions eliminating nuisance variables.
7. Full coupled solve only for survivors.

For `E M + X B = 0`, restrict to a certified basis of `ker B`. Any nonzero `E M v` excludes the family if it remains nonzero for all remaining M parameters modulo the declared gauge relations. Export v, all intermediate products, and the parameter-independence proof. A coordinate witness must also be nonzero in the actual quotient.

The frozen 991 obstruction supplies a regression control. Re-solving only its remaining X or N variables is prohibited unless a premise is changed.

## 7. Stage D: solve the entire closure problem

### D1. Block equations

On an old/auxiliary presentation, let

```text
Qtilde_a = [ Q_a  L_a ]
           [ M_a  N_a ].
```

Modulo the corresponding relation-image witnesses, solve all four blocks:

```text
OO: {Q_a,Q_b} + L_a M_b + L_b M_a - t_ab I = 0
OA: Q_a L_b + Q_b L_a + L_a N_b + L_b N_a = 0
AO: M_a Q_b + M_b Q_a + N_a M_b + N_b Q_a = 0
AA: M_a L_b + M_b L_a + {N_a,N_b} - t_ab I = 0.
```

These ordinary matrix products describe odd operators and their anticommutator. Additional signs in component/bilinear conventions must be derived once and tested. Every block has its own typed source and target. If constraints/gauge relations mix old and auxiliary generators, use the unified presentation rather than independently quotienting incompatible blocks.

Also solve `D_a R=R B_a` and any required reducibility lifts. Higher coherence on a gauge resolution is additional data; field-level closure on coker R does not automatically supply it. Conversely, a curved resolution identity is not field-level off-shell closure.

### D2. Polynomial coefficient system

1. Expand every map in its certified intertwiner basis.
2. Compose sparse operators and collect all momentum monomials exactly.
3. Project into a complete residual basis with certified inverse reconstruction.
4. Eliminate linear variables with exact echelon transformations.
5. Retain the residual polynomial ideal in the genuinely nonlinear couplings.
6. Solve rational branches where feasible; retain algebraic-field solutions only with exact minimal-polynomial/root and reality data.

Fixed gauge maps make many witness equations linear. Variable gauge maps or constraints introduce further bilinear equations and must be included in the family complexity estimate.

Modular discovery guides pivots and candidate branches. A solution modulo several primes is not a rational solution. A unit ideal modulo one prime is not a characteristic-zero no-solution certificate: excluded denominator primes can hide rational solutions. For a negative conclusion reconstruct an exact characteristic-zero ideal-membership certificate, such as `sum f_i g_i=1`, or an exact branch-complete obstruction. Inequality branches use explicit saturation variables and must be checked individually.

### D3. Stopping rules

- **Constructed:** exact maps and witnesses satisfy every original identity.
- **Excluded within family:** complete basis plus an exact contradiction covering all parameter branches.
- **Incomplete:** time/memory cap, incomplete syzygies, unproved basis completeness, or failed reconstruction.

Only the first two are mathematical decisions. Stable ranks in a few degrees do not prove termination. A stopped solver is not a negative result.

## 8. Stage E: action, auxiliary elimination, and physical comparison

### E1. Quadratic invariant

Enumerate all local quadratic pairings at the declared derivative/weight bounds. Implement graded integration by parts: momentum changes sign under formal adjoint, and fermionic field interchange has its parity sign. Derive the actual invariance equation from the Grassmann variation of the action rather than applying an ungraded transpose formula by habit.

Solve gauge invariance, constraint descent of the pairing, supersymmetry invariance, and reality. A null quadratic action is not a solution; require the normalized graviton, three-form, and gravitino kinetic terms and the expected nondegenerate physical sector.

### E2. Auxiliary criterion

For algebraic auxiliaries a, the quadratic kernel has schematic blocks

```text
K(p) = [ K_xx(p)  K_xa(p) ]
       [ K_ax(p)  K_aa    ].
```

After legitimate gauge reduction, an invertible momentum-independent auxiliary block gives local elimination and the Schur complement

```text
K_eff = K_xx - K_xa K_aa^{-1} K_ax.
```

Check this equals the known physical quadratic action modulo local invertible field redefinitions and boundary terms. If the auxiliary block is singular, separate genuine gauge directions and repeat; do not invert `p^2` to force a result. A topological or differential nonpropagating sector requires its own exact cohomology analysis and is a declared alternative to algebraic auxiliaries.

Do not require the eliminated physical laws to remain off-shell closed: eliminating auxiliaries can restore the known on-shell algebra. Closure must hold on the enlarged system before elimination.

### E3. Spectrum and support

Compare Euler-kernel modulo gauge on the nonzero null cone, obtaining the known physical content. Check generic non-null absence of extra dynamical solutions and analyze possible exceptional loci. A finite list of sample momenta is not a global spectrum theorem; use Lorentz covariance plus complete orbit coverage, or polynomial support/Fitting-ideal calculations. Check `p=0` separately without insisting every presentation be locally free there.

## 9. Stage F: parent realization and alternative geometric routes

### F1. Scalar comparison

Present the actual constrained scalar source over S, not merely its generic kernel or a null specialization. Supply a map to the candidate field/gauge module and lifts implementing supercharge compatibility. Prove the claimed kernel/image equality using syzygies and explicit comparison witnesses. The global metric lift alone does not establish three-form/gravitino extraction or auxiliary survival.

Compare local/generic/null/origin statements separately. Never replace an image-then-specialize operation with specialize-then-image without Tor/base-change analysis.

### F2. Original 320 geometry branch

This branch may be used early as a small source-identification investigation, but no large solve is scheduled without:

1. Physical A3 identification rather than a closed candidate with the right representation.
2. Exact relative four-form normalization.
3. Complete physical F assembly with the claimed local-Lorentz descent.
4. Explicit target gauge parameters and K, or a proven complete kernel construction from F.
5. `FK=0`, the physical quotient, and an exact map into the 77-column basis.

The component gauge map cannot fill this missing K slot. Raw W's failed Bianchi test must not be relabeled as a physical four-form.

### F3. Derived formulation

Use existing chain maps and homotopies to identify where the Euler obstruction resides and which extensions could absorb it. A finite ordinary-field strictification requires an explicit functor back to field/gauge data, polynomial operators, and the Stage E test. Ghosts, antifields, and homological contractible pairs are not automatically physical auxiliary fields. The [derived equivalence](https://arxiv.org/abs/2205.14133) organizes the category; it does not supply this strictification for free.

## 10. Separate on-shell selector and origin lane

### O1. Actual carrier presentation

For one sign branch define the actual source-image carrier N over `A=S/(s)`, with `F1 --R--> F0 -> N -> 0`. Establish equality with the intended image, not only an isomorphism on a nonzero null fiber. Bind the branch and source operators; the 935 join is a normalization prerequisite, not this presentation.

Lift all 197 selector components (32 slash rows and 165 three-form rows) to `D_a:F0->F0`, with `D_a R=R H_a`. Define

```text
B = [D, -diag(R,...,R)] : F0 + F1^197 -> F0^197.
```

The projection of `ker B` to F0, modulo `im R`, gives `K=ker Sigma`. Compute its relations, not just generators. An ambient scalar matrix or the old 9,920 gauge family is not a substitute.

### O2. Origin calculations

Let `m=(p_0,...,p_10)`. Compute

```text
T_origin = H^0_m(N)
K_sat = (K :_N m^infinity)
D_origin = K_sat/K.
```

Iterate module colons with complete Groebner bases and exact equality checks, or use a justified regularity bound. Equality of successive colon submodules is a genuine stability certificate when computed as modules; merely equal sampled dimensions is not. Noetherian termination guarantees eventual stabilization but does not supply a practical memory/time bound.

Compute the Hilbert series of origin torsion and saturation defect. Form the torsion-removed carrier and its chosen saturated physical closure, then determine vertex Fitting ideals or minimal local Betti numbers. Distinguish absence of origin-supported torsion from torsion-freeness in every sense.

Compute the natural map `K tensor k -> ker(Sigma tensor k)` and both its injectivity and surjectivity defects using presentations and Tor boundary maps. A specialized zero matrix is not a base-change proof.

Resolve over S first if a finite resolution is needed. Over the hypersurface A, do not assume a finite free resolution; an eventual periodic tail requires its own construction and hypotheses. Do not transplant Betti numbers from the separate curvature module.

**Stop gate:** five working days for presentation feasibility, then reassess. Missing complete relations means no origin GPU launch. This lane earns O1 credit, not off-shell closure credit.

## 11. First nonlinear deformation

Start only after a viable linearized action and auxiliary mechanism exist. Set `S=S2+g S3+...`, `delta=delta0+g delta1+...`. Enumerate cubic invariants and quadratic transformation corrections modulo boundary terms and local redefinitions. Solve `delta0 S3+delta1 S2=0` and the simultaneous first-order gauge/supersymmetry algebra identities without imposing physical Euler equations.

At nonlinear order field-dependent gauge parameters, reducibility, and open-algebra terms must be tracked explicitly. A BV master-equation solution alone can encode on-shell closure; inspect antifield-dependent terms and prove the desired off-shell field-level claim. An obstruction at cubic order excludes the frozen linear architecture and deformation contract, not every alternative.

## 12. Schedule, resource allocation, and decisions

Proposed initial cycle, subject to measured preflight costs:

| Interval | Main result |
|---|---|
| Days 1-3 | P00 convention/provenance manifest; P01 interface draft; P03 category audit |
| Days 4-10 | Portable import and verified closure witnesses; first reduced defect sectors |
| Weeks 3-4 | Targeted positive control and at most two complete family contracts |
| Weeks 5-6 | Exact cheap-screen decisions and first full coupled solve, if feasible |
| Review | Constructed, excluded within family, or incomplete with a concrete blocker |

This is a decision schedule, not a forecast of solving the physics. Allocate the majority of effort to the off-shell defect/extension route. Cap the selector feasibility task and isolate publication/provenance work from the mathematical critical path.

## 13. Main risks and mandatory responses

- **Generic size makes direct matrices prohibitive:** use multiplicity/intertwiner circuits, not a dense 65,536-square allocation per charge.
- **An ansatz is incomplete:** issue an incomplete result; obtain a character/Hom completeness certificate.
- **Rational gauges hide poles:** use them only for diagnostics; return to polynomial membership witnesses.
- **Homotopy is confused with closure:** demand explicit relation-preserving field operators and the coker identity.
- **Constraints hide equations:** audit Euler inclusion and generic support, then perform the action/spectrum test.
- **Unknown origin module:** stop before arithmetic; derive the actual presentation.
- **Fixed-width overflow or unproved tensor-core exactness:** use arbitrary precision or a proved bound, with mutation controls.
- **Scope drift after a failed family:** require a new family identifier and a stated changed premise.
- **Independent verifier shares the producer's bug:** use distinct data paths/algorithms and analytic toy examples, not merely a second launch.

The program is successful operationally when it turns an expensive exploratory run into a reproducible mathematical decision. It is successful physically only when the appropriate L2-L5 criteria pass.
