# Complete four-form quadratic supersymmetry closure homotopy

September 12, 2026.

## Result and boundary

This constructs all seven constant G-to-G components of A2 and verifies

    d_(i+1) H_i + H_(i-1) d_i
       = w I - q_FG,i(xi) q_GF,i(xi)

at every source level i=0..7. Set H_-1=H_7=0. The top-level equation is
checked, not omitted because the target resolution ends. The translation
is the pinned w=xi^T C slash(p) xi, with32 commuting charge coordinates.
No translation coefficient is fitted to make the test pass.

Together with the strict G-to-W cancellation in suite75, this completes
the charge-arity-two closure equation on the entire G source resolution.
It is seven of the32 allowed A2 sector/stage positions. The F and W
source closure blocks, A3, A4, and full curved closure remain unfinished.
This is not an off-shell auxiliary completion or irreducibility theorem.

## Coefficient conventions and the physical translation

The signed A1 convention is A1_i=(-1)^i q_i. Both factors in its square
have the same level, so those signs cancel. With total odd degree for d
and A2, the quadratic equation is dA2+A2d=wI-A1^2.

The underlying physical normalization is explicitly certified in
`cuda/physical_null_susy_closure.cu`:

    {Q_alpha,Q_beta}=2(C slash(p))_(alpha,beta) I.

Hence Q(xi)^2=xi^T C slash(p) xi, with no extra factor2. The retained
Clifford symmetry table from suite75 includes every C S_M, and the GPU
also requires C S_(a) to be symmetric for all11 translation axes.

## Exact scalar composition of the existing maps

The inputs are the actual GF matrices of suite71 and FG matrices of
suite72, not newly chosen supersymmetry representatives. The GPU checks
all8712 stored G and F basis-mask entries against each other, together
with the dimension arrays, before composing them.

In rotated fermion coordinates the GF map is

    y_I = sum_J U_i(I,J) Gamma_upper(J) xi A_J.

The FG map has coefficients V_i(O,I,a) multiplying
xi^T C S_(O xor {a}) y_I p_a. Thus the composition coefficient for
output O, input J, and p_a is

    sum_I V_i(O,I,a) U_i(I,J)
       * eta_J WordSign(O xor {a},J)
       * xi^T C S_(O xor J xor {a}) xi.

Only a small scalar matrix product remains. The GPU performs every one
of10079322 such products. All input coefficients are bounded by2000
and200, with inner dimension at most462; therefore direct FP64 GEMM is
exact integer arithmetic, since

    462 * 2000 * 200 < 2^53.

The code verifies those input bounds, finite integral outputs, and the
absolute output bound. It does not use approximate floating ranks.

If the Clifford factor is antisymmetric, its commuting-charge quadratic
is zero and the canonical scalar coefficient is set to zero. For a
symmetric factor the translation contribution is eta_a delta_(O,J).
Subtracting the composition gives the full scalar defect R_i for wI-A1^2.
The transpose classification is the exact all-mask certificate of suite75.

## Constructive homotopy, not only image membership

Suppose H_(i-1) is already known. Form

    Y_i = R_i - H_(i-1) d_i.

All d_i coefficients are read from the sealed G4SEEDH1 payload. No
separately assumed exterior sign replaces those matrices.

The finite G resolution consists of two Koszul tails, with source forms
of degree4-i and4+i. For a degree-one residual at level i, its constant
lift to the next level is

    low branch:  H_i = [sum_a i_a partial_(p_a)] Y_i /(i+8),
    high branch: H_i = [sum_a eta_a e_a wedge partial_(p_a)] Y_i /(i+5).

The first formula applies to the output form degree3-i of H_i; the second
to degree5+i. Missing exterior degrees are omitted. At i0 this is the
complete constant-column inverse of (p wedge, i_(p sharp)), with the
two recovery factors8 and5. At later levels it is the corresponding
Koszul recovery. Because the current chain residual is closed, these
formulas give the unique constant lift in the stated minimal resolution.

The GPU explicitly constructs the rational matrices, reduces their common
GCDs, and verifies d_(i+1) H_i=Y_i coefficient by coefficient. At i7 it
verifies Y_7=0. All multiplication and accumulation outside the bounded
FP64 product use checked int64 arithmetic.

## Complete coverage and exported coefficients

Counts of formal momentum/field coefficients at levels0..7 are

    1197900,4324419,2940179,1279091,
    303116,33275,1331,11.

Every check passes. These scalar identities cover all charge pairs through
the common Clifford factor; there is no finite momentum or charge sample.
The22528 diagonal translation coefficients provide a wrong-translation-
sign control: reversing w changes each of those verified equations by
its nonzero2w coefficient.

The seven H_i common denominators are

    30,540,945,280,1260,10,11.

Their numbers of nonzero numerator entries are

    107580,167277,88022,29546,5170,110,11.

The largest absolute homotopy numerator is945. The defect denominators
are30,540,3780,7560,504,1260,110,11.

A matrix entry H_i(K,J) multiplies the charge quadratic
xi^T C S_(K xor J) xi. Its row K is a G_(i+1) basis mask and column J a
G_i basis mask, both in numeric mask order. Antisymmetric Clifford
factors have canonical zero scalar coefficients. This fixes the entire
charge-bilinear homotopy, not merely its trace or rank.

GGA2HOM1 stores Stats, eight defect denominators, seven homotopy
denominators, and interleaved level records: the int64 defect array with
row (output G form, momentum axis) and column input G form, followed by
the int64 homotopy matrix when i<7. All scalar matrices are exported.

## Validation and implementation scope

The coefficient arithmetic, products, reductions, and checks run on the
GPU. Host work is compilation, launches, serialization, and hashing.
Custom kernels use checked zero shared memory; cuBLAS may use optimized
library shared-memory kernels. Full memcheck, synccheck, and identical
ordinary reports and payloads are required sealing gates.

This homotopy concerns the finite polynomial resolution of the on-shell
physical module. Gauge-level auxiliary coordinates in that resolution
must not be relabeled off-shell physical auxiliary fields.
