# W-to-F cubic correction: first bounded experiment

September12,20:27 UTC. This is a worknote, not a certificate.
The prototype is queued after the F-to-G cubic sanitizer job. It checks
one canonical cubic monomial and the first128 ambient W0 columns.
No complete W-to-F cubic block has been established.

With A3_i=(-1)^i T_i, the W-source cubic equation is

    d_F T_i - T_(i-1) d_W =
      q_WF,i+1 H_WW,i + q_GF,i+1 H_WG,i - H_FF,i q_WF,i.

There are eight allowed constant maps W_i -> F_(i+2), i0..7.
The terminal residual is at i8. Later endpoints are absent by grading.
The bottom residual is linear in momentum and valued in F1.

## Column charge coefficients

For a cubic monomial(a,b,c) and character K, let
beta=a xor b xor c xor rho(K) xor kappa. Define

    f_col(o,K,X) = [xi_a xi_b xi_c]
      (xi^t C S_(K xor X) xi)(S_X xi)_beta.

Again sum assignments of DISTINCT index values to the linear factor;
use ordinary quadratic coefficients for the remainder. For source W
component M=U xor V and momentum axis u, K=M xor {u}.
The rotated target fermion form character cancels out.

The bottom right-hand side uses:

1. qWF1 HWW0, with intermediate double-form mask L:
   f_col(o,K,L xor {u}) times WF1 * HWW0 scalar entries.
2. qGF1 HWG0, with intermediate G1 mask J:
   eta_J f_col(o,K,J) times U1 * HWG0 scalar entries.
   Here Gamma_upper(J)=eta_J S_J; no Clifford inversion is inserted.
3. HFF0 qWF0, with Fierz mask T:
   ws(T,K)ws(T,T) f_col(o,K,K xor T)
   times the scalar matrix product HFF_T * WF0(u).

The first term uses the actual HWW0 sparse coefficients, not a projector
count or a sample of its entries. GPU column lists retain every nonzero,
with a capacity guard. The next step must cover every source column and
all187 canonical monomials before making a complete-bottom claim.

## Constant inverse and checks

In rotated coordinates d_F2=Pi3 delta, with deletion coefficient
-Gamma^u. Its Euclidean signed-permutation adjoint is -Gamma_lower(u).
Thus the raw constant preimage sums -s_u(beta_res) times the residual
for each deleted form index, with the actual spinor-index transport.
Apply the recorded scalar polynomial

    (B165^2 -1416 B165 +602640 I)/414720.

The prototype checks the resulting map against the ACTUAL d_F2,
including Pi3=I-J/165, on all selected residual components and11 axes.
It does not assume the residual lies in the image. Source projection
and full source coverage will need the later complete construction.

For the bottom scalar product only, the rescaled HFF coefficients are
guarded by10^7 and WF0 by8*10^6. The55-term FP64 dot product is therefore
bounded by4.4*10^15<2^53. This bound does NOT automatically extend to
higher levels: their larger HFF entries require a new bound or exact
limb products. Subsequent sums and inverse applications are checked int64.
No floating-point tolerances or CPU coefficient arithmetic are used.

## Complete bottom prototype

The streamed bottom prototype now passes all187 canonical orbits and
all3025 source columns:1026700125 residual coefficient checks, no mismatch
and no overflow. Its24 source chunks all reduce to denominator933120.
It exports186672750 scalar coefficients, of which122854506 are nonzero,
with maximum normalized numerator163904. Ordinary wall21.47s, user0.26s,
system1.47s. This is not yet a sanitizer-validated full W-to-F chain.

This measurement rules out assuming the bottom output is very sparse:
roughly two thirds of its ambient coefficients are nonzero. Int32 export
with an exact round-trip gate would be smaller than COO here.

An optimization is now being benchmarked on the identical full problem:
precompute the column charge-weight table once, and retain every nonzero
Fierz convolution term in checked sparse lists. This removes repeated
Clifford-sign evaluation from the large residual loop. The optimized
payload must match the baseline byte-for-byte before claiming a speedup.

## Confirmed optimization

The cached charge table plus sparse Fierz lists reduces the identical
full bottom run from21.47s to9.98s wall, about2.15x. Both complete binary
payloads have SHA256
69562ce4e4cccaa2b30e123b9bd14e77c78f9342aea7d4569ef41754126b40a6.
The optimized run retains all1026700125 residual checks. CPU accounting
was0.22s user and1.59s system, not an additive wall-time decomposition.
No sanitizer claim for the bottom prototype has been made yet.

## Next high-level bottleneck and directed optimization

At higher Weyl levels, HWW columns can have thousands of nonzeros.
Repeating qWF*HWW contraction separately for187 charge orbits would
repeat the SAME scalar matrix products. Avoid that before launching
all levels.

For a fixed intermediate XOR mask X and pair B, the first exterior
mask is uniquely U=X xor B. There are at most55 possible rows for X.
Group the actual HWW rows this way, and compute

    P_X(target fermion,axis,source) =
      sum_(U xor B = X) WF_(i+1)(target,axis,U|B) HWW_i(U|B,source).

Then contract P_X with f_col(o,K,X xor {axis}). This separates the
expensive field sum from the187-orbit charge sum. Only nonempty X groups
need storage, and source-column chunking bounds device memory.

HWW is int32 but can exceed32767. Split it into signed15-bit limbs;
with WF entries bounded by8*10^6 and group width55, each dot product is
bounded by55*8*10^6*32767<2^53. Recombine on the GPU with checked int64.
Do not run an unbounded FP64 product on the full HWW numerators.
Use checked sparse lists of the nonzero f_col words when folding P_X.

Previous T_i coefficients can be kept in GPU int32 form after an exact
round-trip gate. Their common denominator must be certified across
source chunks; the bottom prototype happens to have933120 in every
chunk, but later equality must not be assumed. Source deletion can
change the source chunk, so source chunks are NOT independent chains.

## Grouped-word product verified against the full bottom output

The new limb-GEMM grouped-word implementation passes the same full
bottom problem and reproduces the complete payload SHA above. Its wall
11.44s is slower than the cached sparse-column bottom method9.98s.
Do not claim this is another bottom-stage speedup. It is a scalability
tradeoff for higher HWW stages with thousands of nonzeros per column.
The baseline and both optimized variants remain preserved remotely.

For later stages, a preceding coefficient matrix may use different
positive denominators in different source chunks. Retain a denominator
per previous source column, include their GPU LCM in the new residual
denominator, and use the actual previous-column denominator when
composing with d_W. This avoids assuming chunk denominators agree and
avoids treating source chunks as independent complexes.

The target constant inverse after the bottom is ordinary Koszul:
for T_i:W_i -> F_(i+2), i>=1, the raw adjoint has sign
(-1)^(i+3) Gamma_lower(a), and denominator i+4. The actual differential
has sign(-1)^(i+3) Gamma_upper(a). Verify each residual coefficient
against this pinned differential rather than inferring success from
the inverse formula. The terminal residual is at i8.

## Level1 first exact test passes

The new level1 implementation passes all187 orbits on its first128
source columns:86887680 residual checks, no mismatch or overflow.
Each of the first two source chunks has denominator23514624000.
The largest recorded numerator is1048166832, so the int32 export guard
is important and must not be removed. Ordinary wall2.57s, including
loading the entire previous bottom map. The full9075-column run is
now in progress; only the small test has passed so far.

The grouped-word contraction uses847 nonempty XOR groups at this level.
Both matrix products now use exact signed15-bit limbs rather than the
bottom-only FP64 numerator bound. The previous bottom map is retained
as int32 coefficients with its actual denominator per source column.

## Complete level1 and level2 pilot

Level1 passes all9075 source columns and187 charge orbits:
6160200750 residual checks,784025550 output coefficients,530933690
nonzeros, maximum1445274246, no mismatch or overflow. Wall57.96s.
Some source chunks reduce to11757312000, others23514624000. This
confirms that the per-column denominator handling is necessary.

The generic tail driver passes level2 on the first128 columns and
all187 orbits:121642752 checks. Denominator352719360000; maximum
14493683896. These coefficients exceed int32, NOT int64. The new
WFCUBG02 format selects int32 or int64 per chunk with GPU width checks
and exact round-trip checks for every int32 export. Nothing is truncated.

WFCUBG02 header:8-byte magic, then int32(level,187,first,total).
Each source chunk: int32(first,count,width_in_bytes), int64 denominator,
then coefficients[187,target_F_form_count,count] in that integer width.
Final Stats follows. WFCUBG01 is the older level1-only format with no
width field and int32 data. WFCUBST1 is the bottom format with header
(187,first,total), no level field, and int64 data. The generic loader
accepts all three, checks coverage, and restores coefficients plus a
positive denominator for each source column entirely on the GPU.

The full level2 run is underway. Its worker will attempt the first128
columns of level3 only after the complete preceding stage succeeds.
No high-level W-to-F sanitizer claim has been made.

## Complete level2 and memory-safe level3 pilot

The complete level2 run passes17248562100 residual checks, no mismatch
or int64 overflow. It exports1568051100 coefficients with1173932508
nonzeros and maximum16911823498. Wall209.36s, user1.98s, system16.36s.
Some chunks fit int32 after reduction; others correctly use int64.

Level3 passes its128-column/all187-orbit pilot,121642752 checks and
maximum10430338278. Chunk16 takes7.52s; chunk32 takes7.03s, both including
loading the large previous map. Both pass every required pilot identity.
These payloads have different chunk layouts, so no byte-identity claim
is made. Constant injectivity implies their verified coefficient maps
agree on the tested source columns. This small pilot timing is not a
measured full-stage speedup.

The tunable driver accepts WF_CUBIC_CHUNK in1..128 for launch geometry.
The original binary and baseline source remain preserved. No running
job was cancelled or overwritten. The complete level3 run now uses the
tested chunk32 setting. Its worker will attempt level4 on128 columns
only after complete level3 succeeds.

## Phase profiling and exact INT8 backend

The level4 pilot profile measured462.089ms in the Fierz scalar-product
phase,106.213ms in grouped Weyl products,447.427ms in residual folding,
and13.614ms in lifting/verification. These are CUDA-event phase elapsed
times, including intervening launch gaps, not a pure kernel-only trace.

The new INT8 backend splits the bounded signed inputs into base128
signed-magnitude digits. The scaled HFF input needs five digits under
2^30; WF needs four under8*10^6. For each digit-degree, at most four
int8 dot products contribute to an int32 accumulator. Even with512
padded inner slots,4*512*127^2<2^31. Eight digit-degree results are then
recombined with checked int64 arithmetic. No approximation is introduced.
Padding is zero and all pointers/leading dimensions satisfy the regular
TN layout requirements in the official
[NVIDIA cuBLAS12.6 documentation](https://docs.nvidia.com/cuda/archive/12.6.3/cublas/index.html).

On the identical level4 pilot, this reduces the Fierz product phase from
462.089ms to93.279ms, about4.95x. The residual phase is unchanged at
447.320ms. Total pilot wall4.72s versus6.17s includes substantial initial
file-loading and allocation time, so it is not a pure compute speedup.
Both complete pilot payloads have SHA256
46d93e6e083b7e476d6f496459cdca2b209c01475bc73302d1ef6eb4f5107d9f.
All86887680 residual checks remain present. A kernel trace is planned
before attributing the improvement to actual tensor-core execution.
