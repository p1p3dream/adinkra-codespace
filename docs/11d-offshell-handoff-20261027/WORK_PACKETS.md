# Assignable implementation and calculation packets

## Assignment protocol

Assign one packet and one named family at a time. Each recipient first searches the local context index, reads this package and applicable repository instructions, and checks the assigned files for concurrent changes. Do not infer permission to start a later packet.

All proposed paths below are future implementation ownership boundaries. Historical `src`, `cuda`, `scripts`, and `results` files listed in SOURCE_INVENTORY are read-only unless the assignment explicitly names a narrow adapter change. Shared `mod.rs`, crate entry points and top-level manifests belong to the integration owner.

Every result returns:

```text
Packet and family:
Claim and exact hypotheses:
Input artifact hashes and conventions:
Files changed:
Commands actually executed:
Tests and exact coverage:
Constructed / excluded within family / incomplete / failed validation:
Smallest exact witness or missing theorem:
Resource use:
Next permitted dependency:
```

A five-day cap is a scheduling decision, not a mathematical stopping bound. At the cap, an incomplete proof stays incomplete. No package changes historical result status in place.

## P00 Baseline, conventions, and provenance

**Dependencies:** None.  
**Initial scope:** Read-only audit; permitted new packet notes/manifests only.  
**Owns:** proposed `docs/11d-offshell-work/P00/`, proposed `scripts/offshell11/inventory.py`.

### Tasks

1. Read SOURCE_INVENTORY and bind every input needed for P02.
2. Capture current branch/HEAD and hashes of relevant dirty/untracked files without changing them.
3. Build the convention dictionary: signature, C, gamma positions, phases, charge normalization, form weights, basis flattening, polynomial ring.
4. Inventory payload formats, field counts, exact coverage, prototype/seal distinctions, and missing ABI metadata.
5. Record established, conditional, superseded, missing and unchecked claims separately.
6. Record the source equation/version for every imported physical transformation law.

### Deliverables

`baseline.json`, `conventions.json`, `legacy-layouts.json`, `premise-ledger.md`, and resource estimates for read/verification work. Input hashes are actual values, not copied from a prior report without comparison.

**Acceptance:** no ambiguous dimension/phase in the initial import path; missing inputs are explicit blockers.  
**Stop:** ambiguous ABI or altered critical artifact. Do not rerun a producer to make the blocker disappear.  
**Timebox:** three working days.

## P01 Exact algebra and presentation interfaces

**Dependencies:** P00 for final convention binding; tiny schema tests can begin earlier.  
**Owns:** proposed `scalar.rs`, `polynomial.rs`, `sparse_map.rs`, `presentation.rs`, packet-local fixtures.

### Tasks

1. Implement canonical arbitrary-precision Q and optional Q(i) coefficients.
2. Implement checked monomials, typed sparse maps, deterministic composition and serialization.
3. Define presentation, membership, syzygy-completeness and rank-certificate interfaces.
4. Inventory available symbolic-module tooling. Select no production backend until its exportable certificates are demonstrated on fixtures.
5. Implement all type/overflow/term-order tests in IMPLEMENTATION.
6. Demonstrate compilation and test discovery through the reviewed harness.

**Deliverables:** tested reference core, schema examples, backend decision note, compile integration proposal.  
**Acceptance:** independent evaluation agrees on tiny polynomial maps; wrong basis/ring/overflow inputs fail closed.  
**Stop:** no attempt at a full 11D Groebner calculation to validate the API.  
**Timebox:** first working version within one week, then review.

## P02 Portable import of existing polynomial closure

**Dependencies:** P00, P01.  
**Owns:** proposed `legacy.rs`, `conventions.rs` adapters, `docs/11d-offshell-work/P02/`.

### Tasks

1. Parse QGAUGEP1, EQSUSYP1, BOSGAUH1 and FERMEUH1 through audited layouts.
2. Bind 231 actual bosons, 352 fermions, padding and charge-pair enumeration.
3. Export BF/FB, gauge, Euler and homotopy maps as portable typed operators.
4. Verify scaling, including six_FB and J9/H9 denominators.
5. Reconstruct bosonic gauge closure and fermionic gauge-plus-Euler closure.
6. Verify the defect is nonzero when the Euler term is omitted.
7. Prepare full independent replay costs; do not run historical job-launch scripts automatically.

**Deliverables:** portable maps, conversion witnesses, coverage plan, exact fixture results, full replay certificate when separately executed.  
**Acceptance:** original identities are recovered in the pinned convention, with negative controls.  
**Stop:** raw-layout ambiguity, partial coverage, or unexplained normalization discrepancy.  
**Do not:** rebuild the known polynomial laws from scratch or claim imported prototype receipts are a new global seal.

## P03 Generic feasibility and category audit

**Dependencies:** P00; P01 for executable rank fixtures.  
**Owns:** proposed `rank.rs` generic-fiber helpers and P03 notes; coordinate shared rank interface with P01.

### Tasks

1. Prove the generic Clifford divisibility statement with its exact hypotheses.
2. Verify translation-bilinear rank generically and on null controls.
3. Compute generic field/gauge ranks for each proposed family using certified minors and upper bounds.
4. Distinguish finite component quotient, derived complex, constrained quotient, partial charge set, and infinite tower categories.
5. Audit why the existing scalar indecomposability/support theorems do or do not apply.
6. Reject complete-family proposals below the applicable size threshold; allow them only as explicitly partial subblock experiments.

**Deliverables:** `category-audit.md`, generic-rank certificates, family-admissibility records.  
**Acceptance:** independent review confirms both the count and the exceptions.  
**Stop:** if all proposed families fail, request redesigned architecture rather than generating larger matrices for them.

## P04 Defect classes, multiplicities, and compact obstructions

**Dependencies:** P01, P02, P03.  
**Owns:** proposed `defect.rs`, packet-local reduced-basis artifacts.

### Tasks

1. Construct the exact gauge/relation-valued operator subspace with all input indices retained.
2. Reduce the imported Euler-dependent defect modulo that subspace.
3. Split by homogeneous degree and Lorentz representation, including charge-pair multiplicities.
4. Compute complete bases and change-of-basis witnesses in chosen sectors.
5. Find syzygies, rank-factorization necessities and kernel restrictions.
6. Reproduce the frozen 991 witness as a regression fixture.

**Deliverables:** reduced defect presentation or explicitly bounded complete sectors; smallest nonzero residual witnesses; candidate requirements.  
**Acceptance:** reconstruct every reduced defect from the original tensor data and account for all sectors in the claimed scope.  
**Stop:** representation count without actual coefficient maps is incomplete; image-only calculations are not Hom-module factorizations.

## P05 Targeted partial-off-shell positive control

**Dependencies:** P00, P01, P02 interfaces.  
**Owns:** proposed `docs/11d-offshell-work/P05/` and isolated control fixtures, not production family files.

### Tasks

1. Read the full version of the four-off-shell-supersymmetry 11D source and identify its actual field/gauge conventions.
2. Import only the structures needed to test the new closure and auxiliary-analysis machinery.
3. Verify its stated four-charge algebra and translation sector without Euler equations.
4. Demonstrate required gauge compensation and a representative auxiliary cancellation.
5. Mutation-test a necessary auxiliary coupling and its sign.
6. Audit how its reduced manifest symmetry and field counts differ from the 32-charge target.

**Deliverables:** targeted control contract, exact identities and failure mutations.  
**Acceptance:** the machinery distinguishes genuine auxiliary cancellation from Euler-dependent closure.  
**Stop:** source ambiguity or expanding reproduction scope. An uncompleted control does not authorize lowering the final success standard.  
**Timebox:** one week before reassessing scope.

## P06 Complete bounded candidate family generation

**Dependencies:** P03, P04; P01 reference core. P05 must pass before promoting the new solver as validated.  
**Owns:** proposed `intertwiner.rs`, `family.rs`, family-specific basis artifacts.

### Tasks

1. Specify at most two initial family contracts with representations, weights, gauge modules, constraints, derivative bounds and frozen/variable laws.
2. Identify how each family can absorb particular defect classes.
3. Compute complete Lorentz intertwiner bases using highest-weight equations and independent multiplicity checks.
4. Construct descendant/reconstruction maps, including every repeated copy.
5. Separate local field-redefinition redundancies from physical coupling parameters.
6. Partition nonzero-normalization branches without discarding vanishing branches.
7. Run cheap screens and export exact exclusions before constructing nonlinear systems.

**Deliverables:** `family.json`, complete map bases, coefficient counts, parameter branches, complexity estimate, exact screening decisions.  
**Acceptance:** every allowed operator in the stated family is accounted for.  
**Stop:** incomplete Hom basis or generic-size failure. Changing a derivative bound creates a new family version.

## P07 Full field and gauge closure solve

**Dependencies:** P01, P02, P03, P04, P05, P06.  
**Owns:** proposed `equations.rs`, family-local solver artifacts; accelerated implementation only under a separate reviewed execution scope.

### Tasks

1. Assemble OO, OA, AO and AA equations and relation-preservation witnesses.
2. Collect every momentum coefficient for all 528 charge pairs, or prove a complete symmetry reduction and reconstruct all pairs.
3. Eliminate linear parameters exactly, preserving branch conditions.
4. Solve residual polynomial coupling equations with the declared coefficient/reality field.
5. Verify each candidate against all original identities, not only reduced fitted equations.
6. If excluded, reconstruct a branch-complete exact contradiction.

**Deliverables:** full candidate maps and witnesses, or exact exclusion certificate; complete coverage record; unresolved branches if any.  
**Acceptance:** L2 or L1, with P13 review.  
**Stop:** resource cap, failed reconstruction or uncovered branch is incomplete. No solver timeout may be reported as nonexistence.

## P08 Invariant action and auxiliary mechanism

**Dependencies:** P07 constructed result. Small action-parser fixtures may be developed earlier.  
**Owns:** proposed `action.rs`, candidate-specific action and spectrum artifacts.

### Tasks

1. Enumerate local quadratic pairings at declared bounds with graded integration-by-parts conventions.
2. Solve gauge and supersymmetry invariance, reality and physical kinetic normalization.
3. Isolate the auxiliary block, distinguishing gauge singularities from propagating degeneracy.
4. Perform local auxiliary elimination or prove the declared alternative nonpropagating mechanism.
5. Compare the resulting physical action and equations through explicit local maps.
6. Establish physical null content and absence of extra sectors over all relevant momentum strata.

**Deliverables:** invariant action, elimination maps, physical comparison, support/spectrum certificate.  
**Acceptance:** L3, not merely a closed representation.  
**Stop:** only zero action, wrong kinetic terms, extra physical poles, or inverse-momentum elimination. Record a valid L2 result even if L3 fails.

## P09 Scalar or 320 parent realization

**Dependencies:** P00 and a selected source contract for prerequisite investigations; P07/P08 for final L4 comparison.  
**Owns:** proposed `docs/11d-offshell-work/P09/`, narrow new comparison adapters.

### Tasks

Choose one branch explicitly:

- **Scalar:** actual S-ring constrained-source presentation, extraction maps, gauge kernel, supercharge compatibility and physical comparison.
- **320:** A3 identification/relative normalization, complete F, target K, FK=0, local-Lorentz descent, and only then quotient-aware diagnostics.

For either branch, certify image/kernel claims before and after specialization, track real structure, and distinguish a one-way chain map from equivalence. Require actual maps and homotopies/inverses as appropriate to the chosen equivalence notion.

**Deliverables:** source/target presentations, exact comparison witnesses, unresolved singular-locus behavior.  
**Acceptance:** L4 only when the intended local field/gauge realization is proved.  
**Stop:** missing physical map definition. Do not substitute the component G for the target K.

## P10 Actual on-shell selector carrier

**Dependencies:** P00, P01. Independent of P07.  
**Owns:** proposed `selector.rs` presentation interface and P10 notes; coordinate with P11 for shared file edits.

### Tasks

1. Freeze one sign branch and its actual two-constraint source-image carrier over A.
2. Derive complete finite generators and relations and prove the carrier identification.
3. Construct all 197 homogeneous selector lifts.
4. Export `D_a R=R H_a` witnesses and a resource/termination plan for the kernel computation.
5. Explicitly compare with the older physical curvature/gauge presentation and explain why it is or is not usable.

**Deliverables:** actual presentation, comparison proof, selector lifts and relation witnesses.  
**Acceptance:** complete interface, not a fixed-null reconstruction.  
**Stop:** no actual relation matrix or no completeness proof.  
**Timebox:** five working days for feasibility; no origin arithmetic before passing.

## P11 Selector origin, saturation, and base change

**Dependencies:** P10 passed.  
**Owns:** proposed selector-origin calculation module split agreed with P10 and new origin result artifacts.

### Tasks

1. Form the block kernel defining K and compute its complete presentation.
2. Compute origin-supported torsion, saturation and saturation defect using exact module colons.
3. Export Hilbert series and genuine module-stability witnesses.
4. Test local freeness of the selected torsion-removed closure using Fitting/Betti data.
5. Compute both kernel-base-change defects through presentation/Tor maps.
6. Construct further resolution data only if required by the next explicit question.

**Deliverables:** complete origin invariants, selected closure convention, exact certificates.  
**Acceptance:** O1 only. A singular origin can be a valid result, not automatically a failed physical theory.  
**Stop:** presumed regularity bound, missing relations, or transplanted Betti table.

## P12 First nonlinear deformation

**Dependencies:** P08; P09 if the nonlinear target is specifically the parent formulation.  
**Owns:** new deformation namespace agreed at assignment time, not guessed now.

### Tasks

1. Freeze the linearized fields, auxiliaries, gauge data and action.
2. Enumerate cubic action terms and quadratic transformation corrections with complete equivalence handling.
3. Solve the first Noether equation and algebra deformation together.
4. Track field-dependent gauge parameters and reducibility.
5. Prove the resulting field-level algebra is off-shell, not merely a BV encoding of open closure.

**Deliverables:** first-order deformation or exact scoped obstruction.  
**Acceptance:** L5, with no all-order claim.  
**Stop:** no valid linearized auxiliary action. Do not use existing nonlinear action invariance to bypass P08.

## P13 Independent verification and integration

**Dependencies:** packet-specific certificates.  
**Owns:** proposed `certificate.rs`, `scripts/offshell11/verify.py`, integration review and approved shared entry-point edits.

### Tasks

1. Implement a verifier whose critical arithmetic and parsing paths differ from the producer.
2. Check schemas, hashes, dimensions, normalization, completeness and exact identities.
3. Run mutation controls and verify that coverage omissions fail.
4. Review every claim against its hypotheses and certificate type.
5. Integrate isolated modules after compile/test discovery checks.
6. Produce a decision ledger separating mathematical exclusion, invalid implementation and incomplete work.

**Acceptance:** a third party can verify the final claim without rerunning discovery. A producer cannot self-promote its result solely by assembling a passed receipt.

## Parallel scheduling without file collisions

The first wave can contain P00, P01 interface drafting and P03 analytic audit. After P02, P04 is the main mathematical dependency. P05 and P10 are bounded supporting work. P06/P07 wait for complete defect and family contracts. P11 cannot start before P10. P08 and P12 are conditional, not speculative compute queues.

If workers share one filesystem, assign exclusive files and coordinate interface changes before edits. Do not perform git resets, cleans, stashes, branch switches or broad staging to make the workspace convenient. Preserve existing work. No `git add .` or `git add -A`.

## Copyable assignment template

```text
Implement packet Pxx from docs/11d-offshell-handoff-20261027/WORK_PACKETS.md.
Read README.md, ROADMAP.md, IMPLEMENTATION.md and SOURCE_INVENTORY.md first.
Scope: [read-only audit / local implementation], family [id], owned paths [list].
Dependencies accepted: [certificate ids and hashes].
First search prior context and inspect applicable repository instructions.
Do not edit historical results, unrelated files or shared entry points.
Do not push, post, publish, trigger CI, install dependencies or launch remote/GPU jobs.
Do not cancel existing jobs. Report any needed execution as a separate preflight plan.
Distinguish proposed interfaces from existing ones and all incomplete work from exclusions.
Return the packet result format, exact witnesses, tests actually run, and stopping status.
```

For a later explicitly authorized run, replace only the execution clause with the precise run scope, resource cap and shared-lock procedure. No general packet assignment grants unlimited compute or permission to alter other work.
