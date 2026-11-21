# Complete F-to-G cubic supersymmetry correction

## Scope and equation

On the fixed finite physical T-resolution, write A1_i=(-1)^i q_i,
A2_i=H_i and A3_i=(-1)^i T_i. This certificate exports all six constant
maps T_i:F_i -> G_(i+2), i0..5. Their equation is

    d_G T_i - T_(i-1) d_F =
      q_FG,i+1 H_FF,i - H_GG,i q_FG,i - H_WG,i q_FW,i.

The complete residual at i6 is checked to vanish; later endpoints are
absent by the previously certified grading. The signs follow directly
from the three terms A1 A2+A2 A1 on source F_i: after extracting(-1)^i,
their signs are respectively minus, plus, plus. T_(-1)=0.

This is one of the two allowed A3 sector blocks. It is not the W-to-F
cubic correction, the W-to-G quartic correction, full higher closure,
an off-shell completion, or unrestricted irreducibility.

## Pinned coordinates and complete cubic charge coverage

The incoming81-suite index binds the actual A1 and A2 arrays, the finite
resolutions, and the exact cubic finite-subgroup reconstruction. No
coefficient identity is tested only at selected charge-vector evaluations.

For each of the187 canonical ordinary cubic monomials xi_a xi_b xi_c,
define, with beta=a xor b xor c xor rho(K),

    f(o,K,X) = [xi_a xi_b xi_c]
      (xi^t C S_(K xor X) xi)(xi^t C S_X e_beta).

Its coefficient is obtained by assigning each DISTINCT index value of
the triple to the linear factor and taking the ordinary quadratic
coefficient of the remaining multiset. Equal charge indices do not
introduce spurious factorial factors.

For a residual with target mask J and momentum axis u, the total tensor
character is K=J xor {u}. For a constant output with mask N it is K=N.
The target differential has N=J xor {u}, so the selected spinor index
agrees. This momentum-axis character is essential.

The incoming component formulas are equivariant under the finite spin
subgroup: Clifford words transform by the tensor-index characters,
C transforms by the pinned eta factor, and the rotated fermion form
character cancels the conjugation character of its rotation S_I. Taking
products preserves covariance, as do the metric Koszul inverses below.
The row coefficient tensors therefore lie in the kind0 space proved in
suite81. Its exhaustive diagonal constraints force exactly beta and its
signed transport reconstructs every monomial from the187 representatives.
Consequently the checks here cover the full symmetric cubic spinor tensor,
not merely a187-dimensional collection of sampled charges.

## Actual three products

Let V_i denote the recorded scalar qFG array. Let HFF_(i,T) denote the
recorded Fierz coefficient with b_T=xi^t C S_T^-1 xi. In the following
formulas all arrays carry their exported rational denominators.

1. The qFG HFF term is the sum over all528 Fierz masks T of

       ws(K,T) ws(T,T) f(o,K,K xor T)
           [V_(i+1)(u) HFF_(i,T)]_(J,I).

2. The HGG qFG term is

       sum_L HGG_i(J,L) V_i(L,I,u) f(o,K,L xor {u}).

3. The HWG qFW term is

       -2 sum_B HWG_i(J,I|B,u) ws(B,I) f(o,K,I xor B).

The last formula uses qFW=-2 P_W M and the established HWG_i P_W=HWG_i.
It does not remove an unproved projector. Here M uses the actual rotated
fermion coordinates, so its spinor row is C S_B S_I.

The device forms all V HFF scalar matrix products and contracts their
exact sparse charge weights. Every nonzero Fierz weight is enumerated;
a checked capacity bound prevents silently dropped entries.

## Recursion, lifting and source projection

Move the previous term to the right and define R_i as the displayed
three products plus T_(i-1)d_F. The pinned rotated deletion on a source
form of degree r=i+2 is(-1)^(r-1) Gamma^u. Thus its previous-map coefficient
is(-1)^(i+1) eta_u times the actual signed-permutation entry of Gamma_u.
The spinor-column change is evaluated on the pinned matrix, not only
on the XOR permutation.

The exceptional source projectors can be removed from this contraction
because T0 Pi2=T0 and T1 Pi3=T1. Both are explicitly checked, in order:
all P90 columns for T0, and zero rotated column sum for T1. Later source
spaces have the identity projector. The recursion is therefore valid on
the actual finite resolutions and their recorded ambient representatives.

The residual targets G_(i+1) are already in the ordinary two Koszul tails.
For constant preimages, the metric exterior/contraction adjoint gives
inverse factors1/(i+9) on the low-form branch and1/(i+6) on the high-form
branch. The implementation uses the common product of these denominators.
It then checks d_G T_i=R_i against every actual G4SEEDH1 differential
coefficient, including all11 momentum axes and all source columns.
It never assumes an arbitrary residual lies in the image merely because
an inverse formula was written down. The terminal R6 is checked zero.

## Exact arithmetic and validation

The incoming Fierz batches have independently reduced denominators. Their
common denominator and rescaled entries are computed on the GPU. All
scaled HFF entries must have absolute value at most10^9; all V entries
at most2000. Each FP64 dot product has at most462 terms, so its absolute
sum is at most924000000000000, strictly below2^53. Each input and every
intermediate integer sum is exactly representable. Finite, integral,
bounded product outputs are checked before conversion to signed64-bit.

Every later integer sum, product and denominator multiplication has an
overflow guard. Residual and homotopy contents are reduced by GPU GCD;
all divisions are checked exact. No modular rank, numerical tolerance,
charge sampling, or CPU mathematical coefficient arithmetic is used.
Host work performs IO, layout addressing, launching, compilation and hashes.

All custom kernels have checked zero shared memory. Outputs have unique
ownership except explicit atomic statistics/GCD counters. Full memcheck
and synccheck cover custom and cuBLAS library kernels. The runner requires
all four reports and payloads to replay identically. Doubling nonzero
checked outputs supplies a nonvacuity control; it is not an independent
implementation of the mathematics.

## Payload and remaining work

FGA3HOM1 consists of header8, int32 orbit count187, then six records:
int32(level,target G dimension,source F form dimension), int64 denominator,
and int64 coefficients[187,target,source]. Final Stats retains all seven
residual counts, source checks, controls, maximum and arithmetic errors.
The orbit order and complete spinor reconstruction are bound to CHGORBT1.
The recorded maximum includes normalized residuals as well as homotopies.

The eight W-to-F cubic positions and five W-to-G quartic positions remain
separate work. The complete higher action must still be verified through
charge degree six. Gauge-resolution coordinates are not off-shell
physical auxiliary fields.
