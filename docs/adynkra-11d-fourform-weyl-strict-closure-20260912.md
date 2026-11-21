# Strict G-to-W cancellation in the first supersymmetry square

September 12, 2026.

## Result

For all eight source levels of the finite four-form resolution,

    q_FW,i(xi) q_GF,i(xi) = 0

for32 commuting charge coordinates xi, as an exact constant polynomial
operator into the finite Weyl resolution. The factorization includes
every charge pair, not a sample of charges. This is the G-to-W block of
A1^2. It is only one block of the quadratic closure equation. It does
not construct the nonzero A2 homotopies or prove full curved closure,
off-shell completion, or irreducibility.

## Why this cancellation is mandatory

With generator weights c=(4,5,6), an A2 coefficient from G at level i to
W at level i+1 would have momentum degree

    (c_G-c_W)/2 = -1.

No such local polynomial coefficient exists in the fixed graded category
of suite69. Thus the constant G-to-W component of A1^2 must vanish
strictly. It cannot be repaired by an A2 term or by higher charge arity.
The test checks a compatibility condition between independently
constructed first-order blocks, not another parent-family inventory.

There is also a structural expectation: this component induces zero on
the physical module, and a constant chain map inducing zero between the
specified linear minimal resolutions must vanish level by level.
The certificate verifies the actual constructed operators rather than
using that expectation as a substitute for their coefficients.

## Operators and charge factorization

Read the complete scalar matrices U_i from suite71:

    q_GF,i(A)_I = S_I sum_J U_i(I,J) Gamma_upper(J) xi A_J.

Suite70 gives

    q_FW,i(Y) = -2 P_i [Y tensor (xi^T C Gamma_lower(2))],

where P_i is PiW H2 at i0, Q3 H3 at i1, and H_(i+2) thereafter.
For an output biform A|B and input G form J, every term in the
composition is a scalar multiple of

    xi^T C S_(A xor B xor J) xi.

The projection operators preserve A xor B. Clifford multiplication has
integer sign

    S_X S_Y = (-1)^(number of crossings X,Y)
                  product_(a in X intersect Y) eta_a * S_(X xor Y).

The pinned elementary gamma-word joins establish this formula. The
numerical kernel uses it, along with Gamma_upper(J)=eta_J S_J.

For every one of2048 Clifford masks, the GPU constructs C S_M from the
pinned signed-permutation matrices. It checks all32 transpose pairs and
classifies the matrix as symmetric or antisymmetric. Antisymmetric
matrices give identically zero commuting-charge quadratics. For every
symmetric matrix, the computed scalar composition coefficient must be
exactly zero.

## Full projection and coefficient coverage

The Young projectors, PiW, and Q3 are self-adjoint in the ordered tensor
coordinate pairing used here: E^T=F and G^T=L. Therefore applying the
projector to an output coordinate supplies the complete coefficient row
needed for contraction with U_i. The GPU constructs every such row,
including the Weyl trace subtraction at i0 and vector subtraction at i1.
These are the sealed sparse tensor operations used by suites67 and70.

Numbers of full biform/input coefficients at levels0..7 are

    998250,5690025,9383550,8664810,
    4218060,998250,99825,3025.

There are111320 projector rows in total. Of the full coefficient set,
15397965 have symmetric Clifford factors; every one is zero. Removing
the target projector gives4065435 nonzero symmetric-charge coefficients,
so the negative control detects the omitted projection. Antisymmetric
raw coefficients need not vanish and are retained in the payload.

No momentum or charge specialization is used. The common Clifford factor
specifies every diagonal and off-diagonal charge coefficient. For a
symmetric factor the scalar is zero; for an antisymmetric factor the
quadratic is zero by its verified transpose identity.

## Optimization, arithmetic, and payload

The maximum sparse projector support is55, so checked capacity64
replaces the original256. The projector-row Clifford sign is applied
once during row construction. The remaining Clifford sign depends only
on the output row and input G form, so it is factored out of the entire
sum instead of being recomputed for each summand.

The original and optimized complete payloads have identical SHA256:

    3ada55a137b2f994c07c9c40de3ea0b04f0b812e05c81d5a91cc3ed2012d9a8b.

All coefficient arithmetic is exact GPU int64 with checked multiplication,
accumulation, and lossless int32 output bounds. The maximum raw scalar
numerator is617760; maximum projector coefficient is4320. All custom
kernels use checked zero shared memory. Full memcheck, synccheck, and
identical ordinary report and payload replays are mandatory sealing gates.
Host work is compilation, launch control, input/output, and hashing.

GWCLOSE1 stores Stats, sparse-operation Stats,2048 symmetry signs, and
eight row-major int32 raw scalar coefficient arrays. Stage i has
binomial(11,i+2)*55 rows and the suite71 G_i source dimension as columns.
The scalar coefficients include the integer projector numerator and
U_i numerator. To recover the unsymmetrized operator multiply by
-2/[2(i+2)(i+3) times the suite71 denominator], with an additional factor
1/180 at levels0 and1. This scaling is irrelevant to the zero identity
but fixes the interpretation of the retained nonzero antisymmetric data.

The total-parity A1 signs cancel in this composition, since both maps
are at the same homological level. The source resolution ends at level7.
