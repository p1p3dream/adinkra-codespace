# Frozen first auxiliary mixed-residual gate

September 13, 2026. This gate adopts an iteratively enlarged auxiliary tower
as a diagnostic category. Existing old-to-old component laws, derivative
orders, charge basis and timelike canonical gauge remain fixed.

The 793 bosonic seed is exactly
1 + 2 Lambda1 + 2 Lambda2 + 2 Lambda3 + Lambda4.
Its ordered block offsets are (0,1,12,23,78,133,298,463), ending at793.
Use L1 and L2 for degrees1,2,3, only L1 for degree0 and only L2 for degree4.
Import the saved26 coefficient witness, do not solve it again. The device
verifies every imported coefficient against the frozen rational witness.

L is the existing integer injection. Define M36=-sum_j(6c_ij) Mj E,
so the actual added map is M36/36. Old b is integer and f6=6f.
The exact old-fermion prerequisite is

L_a M36_b + L_b M36_a + 6(f6_a b_b+f6_b b_a)-72 B_ab I=0.

It must pass all104857600 ordered-charge matrix entries before any mixed
result is accepted. The three new tensors are

- 216 R_XB = M36_a f6_b + M36_b f6_a;
- R_BX = b_a L_b + b_b L_a;
- 36 R_XX = M36_a L_b + M36_b L_a -72 B_ab I_X.

Every entry for all1024 ordered charge pairs is evaluated. The producer
exports full per-charge/per-seed-block nonzero counts, maximum absolute
numerators, and deterministic coordinate checksums. The factored gamma
circuit plus frozen coefficients specifies every residual coefficient;
the large dense residual arrays are not written to disk. Bin order is
[ordered charge pair,80]: XB has8 row blocks, BX8 column blocks, XX64
ordered row/column blocks. A populated block is not a covariant image
irreducible representation or a certified rank.

Matrix products use integer FP32 inputs with pedantic FP32 accumulation,
without TF32 or reduced precision. Before products, exact GPU bounds
require every absolute-product partial-sum bound below2^24. Every output
is checked integral. Five sets of8192 independently selected products are
recomputed with int64 dots, covering both old prerequisite products and
the three residual products. Those independent dots are sampled, not an
exhaustive second implementation. Normal, memcheck, synccheck and replay
are required; reports and payloads must agree exactly.

Peak planned device storage is below3.5GB. All scientific coefficient
arithmetic runs on the device. Compilation, input parsing, hashing and
file serialization run on the host. No saturation or utilization promise
is inferred from this arithmetic policy.

A complete auxiliary fermion extension, later bosonic layers, common
all-charge factors, actual scalar-U source embeddings, and algebraic
elimination back to supergravity remain subsequent obligations. This
experiment extracts the next missing equations rather than claiming a
793-field completion or off-shell irreducibility.
