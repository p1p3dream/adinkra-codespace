# Exact calculation and artifact contracts

## 1. Proposed implementation layout

Everything in this section is a proposed path, not an existing API. Do not claim these executables or tests work until implemented and verified.

```text
src/offshell11/
  mod.rs                  integration owner only
  scalar.rs               arbitrary-precision coefficient domain
  polynomial.rs           canonical sparse multivariate polynomials
  sparse_map.rs           typed maps and streaming products
  presentation.rs         module presentations and membership witnesses
  conventions.rs          gamma/basis/phase dictionary
  legacy.rs               portable legacy payload adapters
  rank.rs                 exact lower/upper rank certificates
  defect.rs               full-input closure residual classes
  intertwiner.rs          complete representation channel bases
  family.rs               bounded family specification
  equations.rs            linear and nonlinear coefficient systems
  certificate.rs          standalone certificate verification
  action.rs               graded pairings and elimination
  selector.rs             separate A-ring selector calculations
scripts/offshell11/
  inventory.py            read-only inventory and hashing
  preflight.py            artifact, cost and task-plan validation
  verify.py               certificate-only interface
  run.py                  separately authorized execution orchestration
cuda/offshell11/
  modular_blocks.cu       only after reference implementation passes
docs/11d-offshell-work/
  Pxx/                    packet-local implementation notes
results/offshell11/
  <family>/<run-id>/       immutable new artifacts; never legacy overwrite
```

Existing `src/main.rs` is modified in the working tree. No packet edits it opportunistically. Use a reviewed integration patch or a separate test harness after checking the crate layout. Adding a module file does not make it compiled. P00/P01 must determine the smallest safe harness and include compile integration in acceptance.

## 2. Coefficient and polynomial representation

Use canonical rationals backed by `BigInt` in the independent verifier. Normalize denominator positive and gcd one, represent zero uniquely. For `Q(i)`, store two canonical rationals and implement conjugation explicitly. Do not require a basis conversion that removes i unless its correctness is proved.

Momentum monomials use checked `[u16;11]` exponents and a declared term order, initially graded reverse lexicographic with explicit variable ordering. Existing code uses both u8 and u16 exponent vectors; conversions must reject overflow rather than narrow silently. Avoid serializing large integers as JSON numbers: use decimal strings.

Canonical sparse entries:

```text
MapTerm = (row:u64, col:u64, exponents:[u16;11], coefficient:ExactScalar)
```

Sort by `(row,col,monomial)` using the schema's monomial order, combine equal terms, and omit zeros. A map's hash includes its ring, domain/codomain basis hashes, grading, parity, and normalization, not only numerical entries. Checked dimensions prevent a 320-coordinate quotient from being confused with the gamma-traceless 320 representation.

Proposed reference operations:

```rust
// Interface sketch, not currently implemented.
fn compose(a: &TypedMap, b: &TypedMap) -> Result<TypedMap, AlgebraError>;
fn add(a: &TypedMap, b: &TypedMap) -> Result<TypedMap, AlgebraError>;
fn reduce_with_witness(x: &TypedMap, rel: &Presentation)
    -> Result<ReductionCertificate, AlgebraError>;
fn verify_polynomial_identity(lhs: &TypedMap, rhs: &TypedMap)
    -> Result<CoverageCertificate, NonzeroResidual>;
```

Composition rejects incompatible middle basis hashes even when dimensions match. The caller must supply an explicit basis isomorphism to connect them. Scalar factors and Fourier rephasings are maps with certificates, not parser options that alter coefficients invisibly.

## 3. Sparse operator arithmetic

For polynomial matrices `A=sum_mu A_mu p^mu`, `B=sum_nu B_nu p^nu`, compute

```text
(A B)_rho = sum_(mu+nu=rho) A_mu B_nu.
```

Reference algorithm:

```python
for col_block in input_blocks:
    acc = exact_sparse_accumulator()
    for (middle, col, nu, b) in B.terms(col_block):
        for (row, _, mu, a) in A.terms_in_column(middle):
            acc[row, col, checked_add(mu, nu)] += a * b
    canonicalize_and_emit(acc)
```

Estimate pair counts from adjacency lists before allocation. For large results use deterministic sorted runs and a merge-reduce, recording chunk boundaries and hashes. Chunking must not omit cancellations across boundaries. The verifier recomputes selected small fixtures and all final certificate identities; sampled blocks alone do not certify the complete identity.

For superderivatives, reuse the ordered-mask normal form only through an explicit convention adapter. The descending mask order is part of the schema. Verify adjacent swaps, repeated indices, and mixed momentum/derivative products against low-rank exterior Fock models. A left-D and right-Q action must be distinguished.

## 4. Module algorithms and exact certificates

### 4.1 Kernel and image membership

For a homogeneous presentation `R:F1->F0`, membership of x in `im R` must return coefficients h with `x=R h`. Nonmembership requires a nonzero normal form under a complete Groebner basis or an exact separating functional valid for the entire declared degree sector. A failed degree-limited solve means only nonmembership within that degree bound unless completeness is justified.

A complete polynomial kernel requires syzygy generation and completeness evidence, not only a list Z with `R Z=0`. Accept either:

1. A certified Groebner/Schreyer construction with all critical-pair reductions.
2. A complete finite graded computation with a proved terminal degree and exact reconstruction maps.
3. An independently proved structural theorem plus executable generating maps and relations.

External symbolic backends are replaceable discovery tools. Persist their inputs, version and ordering, and export certificates consumable without that backend. Inventory availability before adopting one; no dependency installation is implied here.

### 4.2 Rank proof

To certify rational rank r, combine:

- A nonzero r-minor, verified over Q or modulo a good prime after denominator accounting.
- An exact upper-bound witness, such as n-r independent rational kernel vectors, or an exact rank-r factorization.

Several equal modular ranks alone do not supply the upper bound. For polynomial generic rank, a nonzero specialization minor supplies a lower bound; polynomial identities or fraction-field elimination supply the upper bound. Rank drops at special momenta must be recorded separately.

### 4.3 Linear inconsistency

For `A x=b`, export y with `y^T A=0`, `y^T b != 0` over the coefficient field. The witness is often much smaller than the search. To prove an affine family fails a later identity, reduce that identity across the complete earlier solution affine space, including its homogeneous kernel.

### 4.4 Nonlinear inconsistency

After linear elimination, persist residual polynomials `f_i(c)` in coupling parameters. A sufficient exact no-solution certificate over the algebraic closure is `sum_i g_i(c) f_i(c)=1`. Branch assumptions such as `a!=0` use `u a-1` and are recorded. A rational-solution search failure is not algebraic inconsistency, and complex inconsistency is stronger than a failure of real solutions.

If only a real-semialgebraic obstruction is available, provide its independently checkable certificate and assumptions. Numerical minima, floating residuals, and local optimizers are discovery only.

## 5. Modular and accelerated arithmetic

Choose primes after checking denominators and any representation-basis determinant factors. Example discovery primes used elsewhere in the repository include 1,000,000,007 and 1,000,000,009, but their admissibility must be checked for each input. Keep a distinct unused verification prime as a diagnostic, not a substitute for exact reconstruction.

With primes near 1e9, one product fits unsigned 64 bits, but a long sum may overflow. Reduce after a proven number of terms, use wider host intermediates, or use a verified Montgomery/Barrett implementation. Never accumulate an arbitrary inner product in int64.

CRT/rational reconstruction stops only when the candidate satisfies all original exact equations or a proved coefficient bound makes reconstruction unique. Equal residues across several primes are insufficient by themselves.

Tensor-core arithmetic is optional and requires:

- Every half input is exactly representable, verified by integer round trip.
- A rigorous bound on the sum of absolute products of every accumulation segment, not merely its final value.
- FP32 intermediates within the exact-integer range, with reduced-precision reductions disabled.
- Exact integer residual checks after conversion.
- Small independent integer controls and sign/column mutations.

Do not copy the legacy kernel's numerical bound into a larger architecture. Recompute it from the new dimensions and entry bounds. Prefer integer modular discovery when this proof is awkward.

## 6. Artifact schema

Required logical records, versioned independently:

```json
{
  "schema": "offshell11-task-v1",
  "packet": "P04",
  "family": "to-be-assigned",
  "status": "planned",
  "claim_level": "bounded_degree_sector",
  "ring": {"field": "Q", "variables": ["p0","p1","p2","p3","p4","p5","p6","p7","p8","p9","p10"], "ideal": []},
  "inputs": [],
  "hypotheses": [],
  "coverage": {"expected_blocks": null, "verified_blocks": 0},
  "termination": {"kind": "not_yet_justified", "certificate": null},
  "resource_preflight": null,
  "execution_authorized": false,
  "certificates": [],
  "unresolved": []
}
```

This is a syntactically valid example with deliberate unknowns, not a passed result. Null bounds are not accepted for execution.

Additional records:

- `basis.json`: basis id/hash, dimension, parity, engineering weights, Dynkin labels, copy ids, coordinate order, duality convention.
- `map.json`: domain/codomain, ring id, degree, entries or factor-circuit shards, normalization, input hashes.
- `presentation.json`: generator basis, relation basis, R map, relation-completeness certificate.
- `family.json`: representations, gauge data, variable couplings, derivative bounds, redefinitions, parameter branches, ancestry.
- `coverage.json`: all charge-pair ids, monomials, sector blocks, expected and completed entries, zero blocks included.
- `certificate.json`: exact witnesses, claim scope, verifier version/hash, result and failure details.
- `resources.json`: operation count, nnz estimate, shard sizes, peak host/device bytes, safety margin, run cap.

Binary shards need magic/version, endian, scalar encoding, dimensions, byte counts, content hash, and deterministic index order. Never store new raw language structs. Large representations may use a factor-circuit with complete reconstruction semantics; a descriptive name is not a circuit.

State transitions:

```text
planned -> inputs_verified -> preflight_passed -> authorized -> running
 -> constructed | excluded_within_family | incomplete | failed_validation
```

`passed` is derived from explicit verification checks, never set by a receipt assembler merely because all referenced files exist. A mathematical exclusion is a successful decision; an invalid payload is not.

## 7. Legacy import procedure

1. Hash the producer, runner, includes, validation report and payload.
2. Extract dimensions, constants and written-field order from the producer.
3. Validate ABI/endianness/struct padding against recorded build information. If ambiguous, stop and prepare an exporter on the original ABI without rerunning the research arithmetic.
4. Verify exact payload length and EOF, magic and coverage statistics.
5. Strip padded coordinates only with a certificate that they are identically zero and not physical indices.
6. Restore explicit denominators, BF/FB direction, charge-pair enumeration and momentum ordering.
7. Export portable maps with basis/convention hashes.
8. Compare against independent gamma/gauge formulas on tiny exact fixtures, then all imported witness identities under a separately reviewed replay plan.

For pair enumeration, use all `0<=a<=b<32`, total 528. Do not confuse it with ordered 1,024-pair storage in product arrays. A diagonal anticommutator is twice Q squared; explicitly test the factor of two.

The legacy boson arrays use 66 symmetric h coordinates and 165 three-form coordinates. The fermions use 11 vector slots times 32 spinors. Do not infer antisymmetric-index factorials from these counts.

## 8. Positive and negative test matrix

| Test | Expected result |
|---|---|
| Canonical rational and polynomial round trip | Byte-identical canonical serialization |
| Overflowing u8/u16 conversion | Rejected before arithmetic |
| Mismatched basis hash, same dimensions | Composition rejected |
| Nonzero p^2 map tested over S | Nonzero, not reduced away |
| Same map tested over A=S/(p^2) | Zero only with explicit ideal-reduction witness |
| Tiny exterior/Clifford models | Correct local and generic relations |
| Gauge complex composition | Exact zero with correct source/target |
| Legacy fermionic closure without Euler term | Nonzero residual |
| Legacy closure with gauge and Euler terms | Exact zero |
| Wrong Euler sign or scale | Nonzero residual |
| Dropped momentum coefficient | Coverage failure even if remaining entries pass |
| 232 padded bosons promoted to fields | Schema/dimension failure |
| Frozen 991 kernel restriction | Existing nonzero witness reproduced |
| Generic four/rank-16/32-charge size rules | Correct dimensions with correct hypotheses |
| Local redefinition with determinant p0 | Rejected as globally invertible |
| Reordered mask without sign correction | Superderivative test fails |
| Synthetic origin kernel/base-change example | Nonzero Tor defect detected |

Suggested toy base-change fixture: over `k[x]`, multiplication by x is injective, so its module kernel is zero, but its specialization at x=0 is the zero map on k. The specialized kernel is k. This catches the false inference that kernel and specialization always commute. Add a separate torsion-carrier example to test injectivity defects.

## 9. Resource and operational gates

- No dense `2^32` exterior matrix and no collection of dense 65,536-square supercharge matrices.
- Provide exact block dimensions and preflight estimates before choosing a device algorithm.
- Keep producer, verifier and schema changes separate enough to review independently.
- Use fresh run directories, refuse overwrite, and hash inputs before and after execution.
- Inspect current job progress, device occupancy, and shared-lock ownership before any authorized GPU work. Do not cancel or replace another run.
- Existing runners use `results/scalar_source_certificate_queue/queue.lock`; inspect the active convention rather than inventing a competing lock.
- Separate sanitizer, ordinary execution and replay states; report actual coverage of each.
- Do not claim a sanitizer completed because its log exists. Require exit code and a valid completion summary.
- Do not launch remote work, install packages, push, publish, or trigger CI as an implicit part of a documentation or local implementation packet.

## 10. Rollout and integration

First land schema/reference tests in a new isolated namespace, then portable import, then defect reduction, then family generation. Accelerated discovery is last, after exact reference fixtures work. Integrate new entry points through one owner. Historical results stay read-only, even when an improved interpretation is recorded in a new packet note.

The integration review checks mathematical type consistency, code compilation/test inclusion, complete original-equation verification, measured resource costs, and claim scope. An uncompiled source file or uninvoked test is not an implemented interface.
