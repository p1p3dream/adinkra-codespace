# Strict off shell modulo gauge: the eleven-momentum result

**The selected field is irreducible over rational T in the saturated
sense. It is not an ordinary off-shell supergravity multiplet through
zero.** These statements are compatible, and the second failure
does not depend on a choice of extra representative fields.

Here T is the polynomial ring of all eleven momenta over the
rationals. Use the linear Spin-covariant problem, all 32 charges
before field equations, and the [program's step 5](../../../../11d-linearized-offshell-program-20261201.md):
exclude proper invariant saturated subfamilies of intermediate generic
rank. Saturated means the quotient is torsion-free. This is not
fibrewise simplicity, absolute simplicity on a splitting field, or
merely absence of a local projector.

## Actual object, not a column test

Take the rational generic equation space V of single117, continued
from the marked chart. Use the ordinary polynomial pure-spinor
differential, and define

    P = { a in A³ : D₃ a belongs to V over Frac(T) },
    M = P / D₂ A²,       S = V intersect A⁴.

The [construction and proof](ACTUAL117.md) identify this lattice
with the matched one on the inherited open and extend it over **all**
momentum space. The raw restriction is on fields, not solutions:
D₃ a need not vanish. The ordinary gauge is retained. The geometric
charges preserve P and gauge and obey the translation algebra.
An unrestricted presentation adds genuine relations on a free
cover of P. The rank is 73,400,320. After gauge, the equations
have zero kernel at non-null momentum and precisely 44+84 bosonic
and 128 fermionic states at every nonzero null momentum, with
the ordinary first-normal image. The two geometric 560s have
multiplicity one and are exchanged, not separately rational.
[Checks](ACTUAL117-CHECKS.md) explain the discriminant and the
difference from a parity split.

## Why changing the origin presentation cannot repair it

| Test | Ordinary | Necessary for the selected generic inventory |
|---|---:|---:|
| Loss of incoming gauge rank at zero | 88 | at least 58,672 |
| Literal field cohomology at zero with gauge-invariant regular component equations | 583 | at least 586,663 |

[The stronger character certificates](CHARACTER117.md) replace the
initial bounds 42,966 and 66,781. Their two separate minima cannot
be attained together, even at the level of characters.
These are different lower bounds, not summands. The first uses
[no equations](GAUGE-JUMP.md); the second uses [free-valued
equations](INVISIBLE117.md). For the intrinsic reflexive symbol
instead, the comparison on its specialized kernel to ordinary
field cohomology is zero. The exact dimension of that kernel is
not needed. The [opposite-momentum obstruction](../../p05_117_kinetic_test_20261209/README.md)
also rules out an ordinary regular reciprocal Ward kinetic retaining
both precisely the wave and its ordinary first normal on this
lattice, even away from the vertex.

More generally **every** nonzero-generic-rank finite strict covariant
model with the ordinary gauge jump, or with the ordinary 583 under
regular component equations, is reducible in the stated saturated
sense. The central spin sign times the antisymmetrized charge volume
gives polynomial kernels of intermediate rank. The proof does not
assume that the unknown model has the selected inventory. It says
nothing about arbitrary nonlocal theories, nonlinear completions
or arbitrary nonfree equation targets with different gauge jumps.

## The ordinary ambient parent is different

For N = A³ / D₂ A² the [two volume kernels](TWO-KERNELS.md)
both retain the whole nonzero-null wave. More strongly, the
[explicit mixed reduction](GLOBAL731.md) and [raw gauge check](GLOBAL731-CHECKS.md)
give a strict invariant proper restriction with free discarded rank
47,913,697,280 and retained rank 22,053,988,007,936. The
[cross-pairing criterion](MIXED.md) preserves the ordinary wave
and vertex by removing a unit block with its opposite. The
splitting is over T, not a charge projector. This is neither
a split-off of M nor the proof of irreducibility of M.

## Audit trail

The original proofs have independent hash-bound reviews:
[selected](review-actual117.md), [checks and parity](review-actual117-checks.md), [gauge jump and wave](review-gauge-jump.md),
[visibility](review-invisible117.md), [mixed deletion](review-global731.md).
The new inequalities are separately checked by exact local readers,
not claimed as part of those earlier hand reviews. The original
hashes are reconstructed in [the audit check](check-117-audit.sh)
after the units and rational-base clarifications.
They use the listed archive premises, not a fresh reproduction
of the original physical data. The pinned witness fixes the
generic copy. Selected-column ranks do not decide the field
quotient or the dynamics. No small-inventory search or pending
seven-key enumeration enters the decision.

Run `sh check-actual117.sh` from this directory to check saved
receipts without starting a solver. This verifies provenance,
not theorems by checksum.

## A/B/C check ledger

A specifies the contract, B the upstream data, C the check actually run.
A passed digest check means identity of inputs or receipts, not a new
physical evaluation.

| Result | A: contract | B: upstream trace | C: executed check |
|---|---|---|---|
| Selected module | All 32 charges, Spin, genuine incoming gauge, saturated over rational T | Archive single117, literal lift, punctured comparison, ordinary projection | [Hand review](review-actual117.md); archive and both members bound by the receipt checker |
| Vertex units and intrinsic comparison | Relative tower degree versus doubled first coordinate; no evaluation of a physical stencil | [Tower layers](../../p05_117_vertex_exact_thresholds_20261209/layers.json), two independent relation ledgers | [Rust](ten_117_units.rs) reconstructed 10,11,10 and all 13 labels; dimension 6,128,529 and minimum 8, above 4 |
| Gauge bound | Necessary rank loss, independent of outgoing equations | Paired 560s and full exterior character, plus archived column 33111 | [Primal and dual](ten_117_primal.log): 924 columns, 9 tight, 58,672 |
| Visibility bound | Kernel common to regular gauge-invariant component rows | Same inventory and [graph lemma](INVISIBLE117.md) | [Cost check](ten_v117_independent.log): 504 types, zero failures, 586,663; [cross-check](ten_117_join.log) excludes joint equality |
| Parent kernels and deletion | Distinguish saturated intersections from a momentum-split deletion | [Socle](WAVE3.md), [normal divisibility](MIXED.md), [constant minor](GLOBAL731.md) | [Two-kernel audit](review-actual117-checks.md), [deletion audit](review-global731.md), verified saved ranks and checksums |
