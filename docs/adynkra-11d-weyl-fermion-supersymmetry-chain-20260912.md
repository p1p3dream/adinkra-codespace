# Complete momentum-linear Weyl-to-fermion supersymmetry chain block

September 12, 2026.

## Result and scope

This constructs all ten components of the W-to-F supersymmetry chain
map on the finite physical T-resolutions. Its bottom map is exactly

    Y'=(1/2) Pi2 Z,  Z_cm=p^b Gamma^d W_cm|db epsilon.

Together with suites70,71,72 this supplies all four first-order sector
blocks,36 sector/stage positions in total. They are maps on resolutions
of the on-shell physical module. The coefficient matrices for A2,A3,A4,
the higher curved closure identities, and an off-shell auxiliary
completion remain unfinished. This is not an irreducibility theorem.

## Scalar factorization of every spinor and charge column

A source biform coordinate is U|V, with |U|=i+2 and |V|=2. Set M=U xor V.
Use the pinned rotated target coordinates Y_I=S_I y_I. For a momentum
coefficient p_a, every term has the same Clifford-word factor:

    (q_i X)_I = S_I sum_(U,V,a) p_a C_i(I,U|V,a)
                                S_(M xor {a}) epsilon X_(U|V).

The coefficients C_i are scalar rational matrices. This is not a sample
of charges: the factor specifies all32 input-charge and32 output-spinor
columns. The GPU verifies both left and right multiplication formulas
for every2048-mask,11-axis,32-spinor input. Left multiplication by
Gamma^a has factor

    sign_at(M,a) eta_a^(a notin M),

and right multiplication has factor

    (-1)^(number of indices of M above a) eta_a^(a notin M).

Source projection preserves U xor V: every removed metric pair changes
an index twice. The bottom kernel checks this parity identity for every
nonzero contributing Weyl-projector entry.

## Exact bottom map

The input source is projected with P540/540, the complete Weyl projector
PiW H2 from suite67. For target pair L, momentum coefficient p_b, and
source column U|V, form

    R(L,U|V,b)=eta_b sum_(d != b)
        square(L) RightSign(L,d) sign(d,b)
        P540[(L,ordered_pair(d,b)),(U,V)].

Here square(L)=S_L^2=-product_(a in L) eta_a, and sign(d,b) orients the
second pair. Then apply P90 in the target pair coordinate and divide by
2*90*540. This is precisely S_L^(-1) Gamma^d p^b W_L|db followed by
(1/2)Pi2. In particular the factor eta_b is required: p^b=eta_b p_b.

An initial integration test omitted that factor and failed the first
chain join. The corrected formula passed the full first join before
being extended. The failed exploratory output is not a certificate.

## Why the unprojected source coordinates suffice

The exported arrays use all biform coordinates, not a chosen irreducible
basis. The bottom map factors through PiW H2. Exterior contraction
preserves the first-column Young-relation image im F, up to sign.
Therefore q_(i-1) delta_x annihilates the next Young-relation image
whenever q_(i-1) does. The exceptional removed G^2 V summand at source
level1 is killed because PiW H2 delta_x G^2 V=0, already certified in
suite67. Each lifting operation is linear, so lifting a zero residual
returns zero. Inductively every exported map annihilates the entire
source projector kernel.

Consequently q_(i-1)dW_i=q_(i-1)delta_x, including the two projected
initial differentials. The arrays thus define maps on the actual Weyl
resolution, not only on a larger ambient tensor space.

## First two lifts

For i=1,2, form the complete quadratic residual Y=q_(i-1)delta_x on
every ambient source column. Rotate each quadratic coefficient p_a p_b
by Gamma^a Gamma^b when a<b, or the identity when a=b. After this change
all residual terms share S_M epsilon, independent of momentum and
output form. Apply the explicit degree-two inverse from suite73:

    q_i = H(K) D^T W Y / c.

These products are evaluated, not merely left as unevaluated formal
expressions. After converting back to the common Clifford-word form,
the full scalar coefficients are exported. Each rational denominator
is reduced by a GPU common-GCD calculation.

The GPU independently multiplies the resulting first and second maps
by their actual fermion differentials and compares all quadratic
coefficients against Y. It also checks that every level1 target lies
in imPi3, by vanishing sums over the165 ambient triple coordinates.

## Remaining seven levels and exact verification

For i>=3 the relevant fermion differential is ordinary contraction.
Given Y=q_(i-1)delta_x, use

    q_i = h_form(Y)/(i+3),
    h_form=sum_a eta_a e_a wedge partial_(p_a).

Y has polynomial degree2 and form degree i+1. Exactness of the previous
chain and the finite fermion resolution makes it contraction-closed,
so the Fischer identity gives delta h_form(Y)=(i+3)Y. The GPU does not
rely only on this reasoning: it constructs every resulting coefficient
and directly verifies all formal quadratic chain identities.

Numbers of complete coefficient checks at levels1..9 are

    32942250,197653500,553429800,774801720,553429800,
    197653500,32942250,2196150,39930.

The coefficient of p_a p_b includes both orders when a!=b and one when
a=b. Exact cross multiplication compares rational coefficients. No
momentum specialization or finite-field identity is substituted for
these checks. Source and target both end at level9. Doubling the left
side breaks444326960 baseline equalities.

The final denominators at levels0..9 are

    1620,51840,259200,777600,5443200,
    3628800,32659200,32659200,119750400,2138400.

Maximum absolute numerator is6652800. All arithmetic and denominator
reduction use the GPU with signed int64 overflow checks.

## Exact GPU optimization and payload

Matrix products use cuBLAS FP64 on signed15-bit integer limbs. The largest
inner dimension is10890, and

    10890 * 32767^2 < 2^53.

Thus every product and every possible intermediate partial sum is an
exactly representable integer, regardless of accumulation order. Each
FP64 result is checked finite and integral; limb recombination uses
checked int64 multiplication and addition. This is not approximate
floating-point verification. Input limb-range violations invalidate
the result rather than silently truncating coefficients.

The tail kernels evaluate all scalar coefficients directly and aggregate
counts by warp. Every final coefficient is range-checked and packed to
int32 on the GPU, including a lossless round-trip check. Computation
remains int64; packing cuts artifact storage and transfer in half.
No host coefficient arithmetic is performed. Host work remains
compilation, launches, serialization, and hashing.

All custom kernels are checked for zero shared memory. Optimized cuBLAS
library kernels may use shared memory. Full memcheck, synccheck, and
identical ordinary report/payload replays are required sealing gates.

WFCHAIN1 contains Stats, ten int64 denominators, and ten row-major int32
coefficient arrays. At stage i let n=binomial(11,i+2): the matrix shape is
(n*11) by(n*55), with row (target form I, momentum axis a), and column
(source first-column form U, source pair V). Form and pair indices use
lexicographic tuple order. The input manifests bind both projectors,
all Clifford data, the suite73 inverse matrices, and all preceding proofs.

These are ordinary chain-map components q_i. For the total-parity A1
convention of suite69, multiply stage i by (-1)^i. Combining all four
completed sector blocks then gives an explicit chain-level lift of
the physical odd supersymmetry action. Its square has not yet been
completed with the higher A2,A3,A4 terms.
