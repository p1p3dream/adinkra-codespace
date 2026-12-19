# Frozen gate for the 935 source-target quartic join

September 13, 2026. This contract authorizes only the finite
`935 by 935` representation join needed before any global coefficient-tensor
export. It records one new exact source-action export. It does not authorize
the join launch because the corrected target action and an independent
normalization route are not yet exported.

## 1. Representations and variance

Use the canonical B5 vector-weight order

    (+e1,-e1,+e2,-e2,+e3,-e3,+e4,-e4,+e5,-e5,0).

For the five simple roots, the vector Chevalley matrices are the pinned
matrices `E_i,F_i` in
`src/eleven_dimensional_second_momentum_remaining_recouplings.rs`. The source
action is their four-slot Leibniz action on `Sym^4(V)`. The trace map uses the
invariant vector form

    g(+e_i,-e_i)=g(-e_i,+e_i)=(-1)^(i-1),
    g(0,0)=-2,

with all other entries zero. Thus

    H_4=ker[tr:Sym^4(V)->Sym^2(V)],
    dim Sym^4(V)=1001, dim Sym^2(V)=66, dim H_4=935.

The target is the highest-weight `(40000)` copy with ID 5 in `GRAVSEE1`,
inside `Lambda^8(Q^32)`. The historical target code supplies the formal
spinor Chevalley action `rho_formal` by signed Fock replacement. It does not
yet supply the action on source derivative labels.

Let `S_x` be the ordinary-theta spinor action of a Chevalley generator. The
regular cyclic bridge fixes the derivative-label action and its transport:

    A_D(x)=-S_x^T,
    A_D(x) C=C S_x,
    rho_D(x)=Lambda^8(C) rho_formal(x) Lambda^8(C)^-1.

Consequently a historical target vector `t` must be read in the source-D
basis as `Lambda^8(C)t`. Reusing its old mask coefficients without this
signed complementary-pair transport is forbidden. The desired map is

    B_935:H_4 -> Lambda^8(D),
    rho_D(x) B_935=B_935 rho_H4(x).

Both sides use the same physical momentum. The historical bookkeeping
`p_old=-T p` belongs to the superderivative bridge and must not be applied a
second time to the harmonic quartic source.

## 2. Exact source action now available

The deterministic export

    results/momentum_quartic_935_source_action_v1/source_action.bin

has SHA256

    7f9dc55bf0dd6d1aa75b8d04e5a85d6fb85dcecc7c977d29351bb725bbf2d930.

Its report is

    results/momentum_quartic_935_source_action_v1/report.json

with SHA256

    efd066d9970e2f1ed49494e096e1a0001b5ca220b71e56aa61e7a6faa1437732.

The exporter is

    scripts/export_momentum_quartic_935_source_action_v1.py

with SHA256

    53bf81b9e7de628aa4acc044b7d8a73a219cca943a6d2fd951a45337db930f6f.

It binds the pinned Rust convention at SHA256
`5ad56c0c2f1e74598f914f20e2219e8d872791ea2cd53f076a955c5d4ae1ff27`.
The exact audit contains 1,210 vector-form invariance checks, 10,010 trace
equivariance checks, 25,025 Chevalley commutator checks, and 40,040 Serre
checks. The trace has rank 66 modulo each of `1000000007` and `1000000009`.
Since it has only 66 rows, this proves rank 66 over `Q` and kernel dimension
935. Each of the ten raw actions has 572 nonzeros. Long-root coefficients
have absolute value at most 4, short-root coefficients at most 8, and trace
coefficients at most 12.

The 66,333-byte payload is little-endian:

1. magic `HQ4ACT01`;
2. seven `uint32` values: version, vector dimension, root count, raw source
   dimension, trace target dimension, action count, reserved;
3. the 1,001 sorted four-index basis tuples and 66 sorted two-index tuples;
4. the `11 by 11` signed-byte invariant form;
5. ten CSC blocks ordered `E1,...,E5,F1,...,F5`, each with 1,002
   `uint32` offsets, 572 `uint16` rows, and 572 signed-byte values;
6. the trace CSC block with 1,002 `uint32` offsets, 396 byte rows, and 396
   signed-byte values.

This is the smallest missing exact action export. It contains no target
vectors and makes no join claim.

## 3. Required lowering routes and normalization

The join may launch only after all of the following immutable inputs exist.

1. **Source route.** Starting at the literal highest source vector
   `(+e1)^4`, apply raw, non-normalized source lowerings from the source-action
   payload. Record a deterministic primary PBW word for every new pivot and
   enough alternate words to generate every discovered source relation.
2. **Corrected target route.** Transport the primitive ID-5 highest seed by
   `Lambda^8(C)`, then apply raw `rho_D(F_i)` lowerings. Export each target
   weight block sparsely. This route must be implemented directly in source-D
   labels.
3. **Transport route.** Independently apply the historical formal lowerings
   first and `Lambda^8(C)` second. It must equal the corrected target route
   coefficientwise for every primary and alternate word.
4. **Path agreement.** If source descendants satisfy an exact relation
   `sum_j a_j rho_H4(w_j)h=0`, the target descendants must satisfy
   `sum_j a_j rho_D(w_j)t=0`, and conversely after the 935 pivots have been
   chosen. Equality of dimensions or weights is not a substitute.
5. **Reference normalization.** The zero-weight source vector
   `STF(e^4)` must be exported in the same pinned vector metric and compared
   with `SCALP4S1`. One target value must come from the corrected ID-5 descent;
   a second immutable value must come from an independently implemented
   normalization path. Both must reduce to the same primitive signed integer
   vector before the scalar of the intertwiner is fixed.

The sealed `SCALP4S1` payload is not the second route. Its producer reads the
same ID-5 payload, performs one lowering path, and explicitly reports
`source_intertwiners_joined=false`. The source `STF(e^4)` coordinate vector
is also absent. Therefore the launch gate is currently closed.

## 4. Global coefficient bound

The bound is derived before selecting an arithmetic width. The highest
weight is `(40000)`, represented by doubled weight `(8,0,0,0,0)`. The
difference from the lowest weight is

    (16,0,0,0,0)=8 alpha_1+8 alpha_2+8 alpha_3+8 alpha_4+8 alpha_5.

Hence every raw lowering word has length at most 40. On the raw symmetric
source, an output coefficient receives at most four slot contributions of
absolute value at most two. On degree-eight exterior target blocks it
receives at most eight signed replacement contributions. Thus each lowering
has `l_infinity` row norm at most 8.

The primitive ID-5 target seed has 198 nonzero coefficients and maximum
absolute coefficient 7, as read from the bound `GRAVSEE1` payload. Therefore

    source descendant maximum <= 8^40 < 2^121,
    target descendant maximum <= 7*8^40 < 2^123.

These bounds assume raw lowering. Intermediate gcd normalization, rational
reconstruction, or unrecorded rescaling is forbidden.

Let `S` be the `1001 by 935` integer source descendant matrix, and choose the
lexicographically first nonsingular 935-row minor `A`. The factored join maps
the corresponding source PBW columns to target PBW columns. A raw quartic
coefficient is then an entry of `T A^-1`. Hadamard and Cramer's rule give

    |det A| <= (sqrt(935)*8^40)^935 < 2^116814,
    |cofactor(A)| < 2^116689,
    numerator(T A^-1) <
      935*(7*8^40)*(sqrt(934)*8^40)^934 < 2^116821.

The same determinant bounds every reduced denominator. This is a conservative
global proof bound, not an observed maximum. It rules out a justified
signed-64 or signed-128 final export. GPU-first discovery must use modular
arithmetic and enough independently verified CRT modulus to exceed twice the
stated numerator bound, followed by exact rational reconstruction and a full
integer residual replay. A smaller arithmetic width may be adopted only
after a new proved bound, not from the observed seed maxima 7, 90, or 720.

No dense ambient allocation is permitted. The raw source is `1001 by 935`,
the compressed join is `935 by 935` with 874,225 possible entries, and target
vectors are streamed by exterior weight block inside the
10,518,300-dimensional degree-eight ambient space.

## 5. Mandatory mutations

Every immutable four-mode run must execute and detect all four mutation
families:

1. flip one coefficient sign in the source short-root action, which must fail
   the source Chevalley or intertwining residual;
2. delete one nonzero target lowering contribution, which must fail direct
   versus transported lowering and a path relation;
3. alter one trace-subtraction coefficient in `STF(e^4)`, which must fail the
   exact source trace and reference comparison;
4. change the primitive reference normalization by a nonunit scalar or sign,
   which must pass homogeneous intertwining but fail the separately pinned
   normalization gate.

Mutation counters must be nonzero and reported separately. A single generic
`mutation_terms` count is insufficient.

## 6. Launch and boundary

The future runner must bind the source payload/report/exporter, both target
lowering-route sources and payloads, the independent normalization payload,
the `GRAVSEE1` and `SCALP4S1` seals, and the immutable regular cyclic bridge
seal. Only after source review, dependency hash preflight, duplicate-job
check, remote compilation, and acquisition of the shared GPU lock may it run
`memcheck`, `synccheck`, `normal`, and byte-identical `replay`.

No such run was launched here. The exact missing blocks are the sparse
source-D target action/transport export, alternate lowering-path relation
data, the source `STF(e^4)` vector, and an independent target normalization
route. Until those exist, neither the 935 join nor the global `B(D,p)`
coefficient tensor is an artifact.

Bound immutable inputs:

| Path | SHA256 |
| --- | --- |
| `results/constrained_construction_regular_cyclic_source_bridge_v1/sealed_report.json` | `f60e0f05db0da65bf9e6258778984b26fc293addbbe5a6f27c8e5803505d64c4` |
| `results/graviton_repair_target_seeds_v1/sealed_report.json` | `5df6a9fc11ede5946b76706a2095b3473609a0671a4ee74bf5a36b0acade12bc` |
| `results/graviton_repair_target_seeds_v1/device.json.bin` | `82d35901dc77cfda838a914874f757d88ba40cca61fe282415cb4aee8707c025` |
| `results/momentum_quartic_scalar_seed_v1/device.json.bin` | `d43090ac2d0bbdebe513b932ed9ac53acbdb61694ac932244f959d0683aa212c` |
| `cuda/graviton_repair_target_seeds_v1.cu` | `251bae1f902f8acd88da0eb5803bb2868ff5c46e0dc6fa6c55ea356f33b047ae` |
| `cuda/momentum_quartic_scalar_seed_v1.cu` | `2df7821ef66a8de14b011a88a6231c897b89b2689229dcbde96aeda8ed4091f3` |
| `cuda/scalar_constraint_weight_basis.cuh` | `95c638661dd785c489f6a935be26089eccd5e9b6f14cb11f8c5dde588ad00d61` |
