# 11D off-shell research implementation handoff

**Version:** 1.0  
**Date:** 2026-10-27  
**Status:** Implementation specification, not an execution authorization  
**Primary endpoint:** Local linearized 11D supergravity with 32 supersymmetries closing modulo gauge without equations of motion, followed by an auxiliary-field action test.

## Read in this order

1. [Technical roadmap](ROADMAP.md): mathematical definitions, calculations, decision gates, alternatives, and stopping rules.
2. [Implementation contracts](IMPLEMENTATION.md): data structures, exact algebra, legacy adapters, verification, and resource discipline.
3. [Work packets](WORK_PACKETS.md): assignable scopes, dependencies, deliverables, tests, and copyable handoff instructions.
4. [Source inventory](SOURCE_INVENTORY.md): existing implementation entry points and the limits of each result.
5. [Machine-readable packet plan](PACKETS.json): 14 packet identifiers, completion dependencies, proposed caps, and explicit not-started/no-execution status.

The critical path is:

```text
P00 baseline/conventions -> P01 algebra/presentations -> P02 imported closure
          |                         |                       |
          +-> P03 size/category -----+-----------------------+
                                    |
                       P04 defect classes and screens
                                    |
             P05 control + P06 complete candidate families
                                    |
                        P07 full closure certificate
                                    |
                       P08 action/auxiliary certificate
                                    |
                P09 parent realization -> P12 deformation

P10 actual selector carrier -> P11 origin calculation  [separate on-shell lane]
P13 independent verification accompanies every promotion.
```

## Important correction to the preliminary program

The repository already contains full component polynomial closure identities on 231 bosons and 352 fermions, with gauge and Euler witnesses. Import, normalize, and independently verify those artifacts. Do not start by reconstructing their entire computation. The missing off-shell operation is eliminating the Euler-dependent defect through a justified enlarged field/gauge system, not discovering that defect for the first time.

## First assignments

- **P00:** immutable baseline, artifact inventory, convention dictionary, unresolved-premise ledger.
- **P01:** exact presentation and certificate interfaces, initially with tiny fixtures only.
- **P03:** audit the generic Clifford-size gate and categorize proposed routes.

P01 interface drafting may overlap P00, but final adapters must bind P00's conventions. No production arithmetic begins until the relevant inputs and resource preflight pass. A packet assignment permits only its stated work. It does not authorize remote runs, publishing, pushing, CI, or modification of historical results.

## Success levels

| Level | Required output | Does not establish |
|---|---|---|
| L0 | Verified legacy component identities | New off-shell physics |
| L1 | Exact obstruction for a complete bounded family | Universal nonexistence |
| L2 | Polynomial 32-charge closure on the declared field/gauge module | Auxiliary interpretation or correct action |
| L3 | Invariant action, local auxiliary elimination, correct physical spectrum | Scalar prepotential or nonlinear completion |
| L4 | Explicit local parent/gauge realization | Nonlinear completion |
| L5 | First nontrivial nonlinear deformation passes | All-order existence |
| O1 | Actual on-shell selector presentation and vertex analysis | L2 or L3 |

No new research kernels, executions, or results are supplied by this documentation package. Proposed APIs and paths are labeled as such. Read the packet's stopping rule before starting it.
