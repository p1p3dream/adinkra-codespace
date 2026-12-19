# Complete Weyl-to-Weyl quadratic supersymmetry homotopy

## Statement and boundary

This certificate exports the nine constant W-to-W A2 maps and verifies
all ten Weyl source levels, including the terminal condition. Together
with the preceding G and F diagonal calculations, it completes all
three diagonal quadratic blocks. The momentum-linear W-to-G block is
still required for full arity-two closure. Higher closure and off-shell
irreducibility are not asserted here.

## One exact charge factor per component

Use the pinned scalar WFCHAIN1 matrices, the FW chain q_FW=-2 P_W M,
and the finite double-form Weyl resolution. For source U|V and target
A|B let J=U xor V and M=A xor B. In rotated fermion coordinates,
M contracts with xi^T C S_D S_I, while q_WF contributes S_(J xor {a}) xi.
Every term in a given square coefficient therefore has the same charge
polynomial

    xi^T C S_(M xor J xor {a}) xi.

Young and trace projectors preserve the XOR mask. For each target row
and intermediate fermion form I, the remaining pair is uniquely
D=M xor I. The scalar FW contraction is consequently a matrix with
entries

    L[row,I]=P[row,(I|D)] word_sign(D,I),

zero if D is not a two-form. Multiply this matrix by the corresponding
WF scalar coefficients and the common sign word_sign(M,J xor {a}).
All normalization factors, including the-2 in FW, are retained.

The full symmetric/antisymmetric Clifford-bilinear classification from
suite75 applies to every mask, including words above degree five. A
coefficient multiplying an antisymmetric matrix is exactly zero as a
polynomial in commuting xi. Every symmetric factor is nonzero, and its
scalar residual must vanish. This is complete charge coverage, not a
selection of favorable charge evaluations or a528-fold independent
sampling assumption.

## Minimal sources and recursion

At Weyl stage i, r=i+2 and the source projector is

    P0=PiW H2, P1=Q3 H3, Pi=H_(i+2) for i>=2.

The actual differential is d_i=P_(i-1) delta_x. On ambient double forms,
d_i P_i=d_i: the Young relation image is killed because delta_x
anticommutes with the relevant column transfer, and the exceptional
G-squared vector kernel was explicitly checked in suite67.

Define, with H_-1=H_9=0,

    R_i=w P_i-q_FW,i q_WF,i-H_(i-1)d_i,
    d_(i+1)H_i=R_i.

The total-complex signs(-1)^i on A1 cancel in its square. The translation
is w P_i, never an ambient identity at a projected source. The incoming
WF maps factor through P_i. The previous homotopy also factors through
its source projector, as follows inductively from the verified equation,
its projected target, and constant-degree injectivity from suite78.
Thus H_(i-1)P_(i-1)=H_(i-1) justifies removing that projector only inside
the composition H_(i-1)d_i. No minimal-source relation is discarded.

All terms in the recursive coefficient carry the same Clifford bilinear.
The H_(i-1)d_i term uses eta_a times the exterior deletion sign in the
source first factor. This has the same XOR mask as the square and
translation terms, so the scalar recursion is exact.

## Lifting and verification

Apply the fully certified constant right inverse from suite78:

    H_i = I_(i+3) P_(i+1) E_p R_i.

The inverse polynomials are read from WCONINV1, not re-estimated. The
Young/trace projections and these polynomials are self-adjoint in the
pinned coordinate pairing and commute on fixed bidegree; sparse columns
can therefore be used as rows when applying the lifting operator.
The operator rows are constructed with the same bounded double-form
library, and every entry is checked to preserve the XOR mask.

For every target row, source column, and momentum axis, apply the actual
projected differential to the candidate H_i and verify equality with
R_i. At i9 the entire residual is required to be zero. This checks all
ambient coefficients of the chosen descended operators, not only their
values on a null momentum slice. Constant-source injectivity supplies
uniqueness of each projected lift and the source-factorization induction.

The bottom generated projector is also joined to the pinned physical
P540 by all9150625 matrix entries: the generated2160 PiW H2 equals
4 P540. Its separately developed bottom prototype agrees in denominator90,
nonzero count294525, and maximum numerator72.

## Exact arithmetic and implementation

All mathematical coefficient work runs on the GPU. Scalar square
products use FP64 integer GEMMs with explicit input bounds:

    inner dimension <=462,
    left coefficient <=20000 in absolute value,
    right coefficient <=8000000 in absolute value.

The absolute sum of products is at most73920000000000, below2^53.
Every partial sum is therefore exactly representable; returned entries
are checked finite, integral, and within that bound. This is not a
floating-rank or tolerance certificate. Remaining products and sums use
checked signed64-bit arithmetic. Denominator ranges, gcd reductions,
exact divisibility, and int32 payload packing are guarded explicitly.

Source columns are streamed in batches. A first residual pass computes
a common exact content, and a second pass builds and verifies the lifts
using the resulting common denominator. The previous full homotopy is
retained on the GPU for the next recursive stage. Coverage and control
counts use64-bit counters where totals exceed unsigned32-bit range.

Sparse export uses a GPU integer prefix scan to assign deterministic
positions. Both directions of the sparse representation are verified:
every nonzero dense coefficient has its exact listed entry, and every
listed entry is nonzero, matches the dense coefficient, and has a strictly
increasing valid index. No zero omission can hide an untested coefficient.
CUB's two-phase scan API is documented in the
[official reference](https://nvidia.github.io/cccl/unstable/cub/api/structcub_1_1DeviceScan.html).
Integer scan sums are below signed32-bit range for each individual matrix.

Custom kernels are checked for zero shared memory. cuBLAS and CUB library
kernels may use shared memory and are covered by complete memcheck and
synccheck runs. Host compilation, orchestration, input/output, and hashing
remain CPU work. No claim of zero host utilization is made.

## Export and certificate requirements

WWA2HOM1 contains nine records. Each starts with four int32 values:
(level,target ambient dimension,source ambient dimension,nonzero count),
followed by one positive int64 denominator. Each nonzero entry is two
int32 values(flat row-major index,numerator). Omitted entries are zero.
Each matrix entry multiplies xi^T C S_(M_target xor M_source) xi. Basis
orders are the pinned lexicographic first-form order and two-form order.
Final Stats and biform Stats records contain complete coverage and
arithmetic diagnostics.

A valid seal requires complete memory and synchronization checks, identical
ordinary report/payload replay, and the incoming78-suite integrity index.
Retrieval audits check artifact integrity, not independent mathematical
peer review. The full W-to-G A2 block, A3/A4, residual identities through
charge degree six, and any off-shell completion remain separate work.

## Measured batching comparison

Increasing the source batch from128 to1024 retained the complete matrix
payload,4733887624 bytes, with SHA-256
9127c828ed78f061a875a3562d246f4029f55f645cd5cd028d82674821ada591.
The final diagnostics additionally check exact divisibility and the
reverse sparse-listing relation, so the diagnostic trailers differ.

Measured ordinary runs were38.98 seconds wall and9.22 CPU-seconds for
the initial version, versus39.62 seconds wall and4.73 CPU-seconds for
the larger batch with the extra checks. This is not a wall-time speedup;
the larger batch reduces host overhead while preserving roughly the
same wall time. CPU-seconds are not an additive partition of wall time.
Compilation, sanitizers, transfer, and retrieval hashing are excluded
from those two ordinary-run timings.
