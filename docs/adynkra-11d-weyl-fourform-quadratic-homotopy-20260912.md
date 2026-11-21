# Complete W-to-G quadratic supersymmetry homotopy

## Statement and scope

This certificate exports the seven momentum-linear W_i to G_(i+1)
quadratic homotopies and verifies all eight nontrivial source residual
levels, including the terminal condition at i7. The i8 and i9 targets
are absent by the previously certified grading. Together with the
preceding diagonal blocks and strict G-to-W cancellation, this completes
A2 on the chosen finite physical resolution.

It does not certify A3/A4 or the remaining identities through charge
degree six. It is not a physical auxiliary-field completion, an off-shell
formulation, or an unrestricted irreducibility theorem.

## Exact scalar composition

The FGCHAIN1 and WFCHAIN1 matrices use the same rotated fermion basis.
For output G form J, source Weyl double form U|V, and momentum axes a,b,
the complete square has the common charge polynomial

    xi^T C S_(J xor U xor V xor {a} xor {b}) xi.

Its scalar coefficient comes from a matrix product with rows(G,a),
columns(source,b), and the intermediate fermion form as inner index.
Multiply by word_sign(J xor {a},U xor V xor {b}) and add the swapped
momentum term only when a!=b. Every Clifford sign and rational input
normalization is retained. The complete symmetric-bilinear table from
suite75 removes exactly the antisymmetric, identically zero charge factors.
There is no translation term in this off-diagonal block.

For each source stage i solve

    d_G H_i + H_(i-1)d_W = -q_FG,i q_WF,i,
    H_-1=H_7=0.

The previous-map term uses exterior deletion of the source first form
with eta_a and its ordinary wedge sign. It has the same Clifford factor
as the square. Both orders of distinct momentum axes are included.
All66 quadratic momentum monomials and every symmetric charge factor
are checked; there is no selected charge or momentum sampling.

## The first actual Fischer solve

The program reads the parity blocks K, their basis masks and axes, and
h(K) from the actual sealed suite72 payload. It does not rely only on
the earlier source's successful image test. For the new residual Y it
computes

    Z=h(K)Y,
    h(K)=-K^3+30K^2-305K+1200,

and explicitly verifies KZ=1404Y at every coordinate. There are21780
quadratic four-form coordinates per Weyl source column. A block is
indexed by Q=J xor {a} xor {b}; its common charge matrix is
C S_(Q xor U xor V), so the Fischer operation preserves the charge factor.

Apply the two outward Koszul adjoints to Z and divide by1404. For an
output G1 form J and surviving momentum b, the derivative over axis a
has coefficient

    sign(J xor {a},a) * (low ? 1 : eta_a) * (1+(a==b)).

On the low branch a is outside J; on the high branch it is inside.
The factor2 for a repeated momentum axis is retained. These signs use
the exact G4SEEDH1 convention: low wedge carries no eta and high
contraction carries eta.

## Later lifts, source projections, and the terminal condition

For i>=1 the same quadratic contraction is divided by i+9 on the low
branch and i+6 on the high branch. These denominators are the relevant
Koszul degree scalars. Every resulting H_i is checked against the actual
G4SEEDH1 DStep array, not only a symbolic inverse formula. At i7 the
complete residual must vanish without a next homotopy.

Unlike the constant diagonal lifts, these H_i are linear in momentum;
constant-degree injectivity is not a uniqueness argument for them.
Source factorization H_i P_i=H_i follows instead from the fixed linear
lifting operators acting only on target polynomial coordinates. They
commute with right composition by the constant source projector. The
Weyl projectors preserve U xor V, as does the Clifford-factor reduction.
The prior differential relation d_i P_i=d_i and the incoming WF source
factorization therefore establish R_i P_i=R_i inductively. This justifies
removing P_(i-1) inside H_(i-1)d_i, without discarding source relations.

## Arithmetic and coverage

The square products are exact bounded-integer FP64 GEMMs:
inner dimension at most462, FG coefficients at most2000, and WF
coefficients at most8000000 in absolute value. The absolute sum of
products is at most7392000000000, below2^53, so every partial sum is
exactly representable. Returned entries are checked finite, integral,
and bounded. All following products, sums, denominators, gcd reduction,
and divisibility checks use guarded signed64-bit GPU arithmetic.

Source columns are streamed in two passes, first for common content and
then for lifting and full verification. The previous entire H matrix
remains on the GPU. All coefficient arithmetic stays on the device;
compilation, launches, input/output, and hashing remain host work.
Custom kernels are checked for zero shared memory. cuBLAS kernels may
use shared memory and receive complete memory and synchronization checks.

The payload WGA2HOM1 contains seven records. Each has three int32 values
(level,target G dimension,source Weyl ambient dimension), one int64
positive denominator, and int32 numerators in(target G,source Weyl,
momentum axis) order. Packing is verified by exact round trip. Each
coefficient multiplies

    p_a xi^T C S_(target G mask xor source Weyl XOR mask xor {a}) xi.

Basis order is the pinned ascending-mask G order and lexicographic Weyl
form order. Final Stats contains the complete coefficient, Fischer-image,
packing, and arithmetic gates.

A seal requires both sanitizers, identical ordinary report/payload replay,
and the incoming79-suite integrity index. Integrity audits are not an
independent mathematical review. Even a complete A2 does not establish
full curved closure or off-shell irreducibility.
