# Remaining quartic equation and finite final-closure route

September12,20:50 UTC. Worknote only. Actual A4 is not implemented.

## A4 signs and allowed positions

Write A1_i=(-1)^i q_i, A3_i=(-1)^i T_i, and A2_i=H_i.
Choose A4_i=Z_i, with physical parity even and homological shift3.
On source W_i the order-four equation is

    d_G Z_i + Z_(i-1) d_W = -(
       q_FG,i+2 T_WF,i + T_FG,i q_WF,i
       + H_GG,i+1 H_WG,i + H_WG,i+1 H_WW,i).

Both A1/A3 compositions have positive signs, because their two factors
contribute(-1)^i twice. The A2/A2 products are positive as well.
Z_i:W_i -> G_(i+3) is constant for i0..4. Check the terminal residual
i5. The constant low/high Koszul inverse factors are1/(i+10) and1/(i+7).

The residual tensor character is K=G_mask xor source_W_mask xor axis;
the constant output character omits the momentum axis. Use the full
signed quartic reconstruction certificate, not unsigned orbit inventory.

## Directed contractions

For qFG*TWF, remove each distinct charge index from the quartic monomial
as the linear charge and obtain the remaining cubic coefficient from
the actual kind1 reconstruction. The scalar matrix product V*TWF can
be reused across quartic coefficients. Similarly TFG*qWF uses the kind0
reconstruction and the scalar TFG*WF product.

For the A2/A2 terms, use the exact quartic coefficient in

    (xi^t C S_P xi)(xi^t C S_(K xor P) xi).

Enumerate distinct ordinary quadratic sub-multisets, without spurious
factorials for repeated charge indices. Only the allowed quartic
character/orbit pairs need a weight table. There are104720 such pairs,
so a table over2048 Clifford words has about214 million sign entries,
not a full2048 by1768 by2048 array.

The HWG*HWW field contraction has the same grouped-middle-Weyl structure
already checked in the W-to-F cubic calculation: at most55 component
rows for each intermediate XOR mask. Reuse scalar products before
contracting charge coefficients. Preserve bounded limb arithmetic;
large preceding coefficients must not enter an unbounded FP64 dot product.

## Orders five and six need not be a blind tensor expansion

The sealed grading theorem gives the only possible later residuals:
R5 consists of constant F-to-G and W-to-F maps of homological shift3;
R6 consists of constant W-to-G maps of shift4. Their slot counts are12
and4. All residual spaces at order>=7 are absent.

Once the FULL equations through order4 are actually verified, the formal
Bianchi identity [D,D^2-w]=0 implies

    d R5 - R5 d = 0,

and, after R5=0, the same equation for R6. At source level0 the right
side is zero. Their targets are already in constant-injective Koszul
tails of the explicit G and F resolutions. Thus R5,0=0. Inductively,
if the preceding source level is zero, d R5,i=0 and constant injectivity
gives R5,i=0. Repeat for R6.

This is an exact finite deduction from the verified lower equations and
constant injectivity, not extrapolation from a run of zero kernels. A
final certificate can bind a checked formal noncommutative expansion of
the Bianchi identity, the complete endpoint/grading inventory, the actual
lower-equation receipts, and each required constant-injectivity identity.
If used, label the higher zero residuals as algebraically deduced, not as
directly materialized quintic/sextic coefficient arrays. An independent
raw contraction test would be additional validation, not a substitute
for or prerequisite to this proof.

This route is conditional on finishing the actual W-to-F cubic maps and
all five quartic maps. Neither condition is complete at this checkpoint.
Even its successful conclusion concerns the fixed ON-SHELL resolution,
not an off-shell auxiliary completion or unrestricted irreducibility.

## 21:21 UTC: directed quartic implementation queued

The entire W-to-F cubic family now passes ordinary exact checks, including
its terminal zero residual. Full-size validation is running separately:
scripts/run_weyl_fermion_cubic_validation.py, worker599201. It sanitizes
and replays all nine stages, retains each stage's output, and checks
byte identity across four modes. It explicitly does not declare a new
certificate suite. GPU locking is per stage so bounded quartic tests can
interleave without concurrent memory contention.

New quartic products code enumerates every allowed character/orbit pair
from suite83. It computes quadratic-times-quadratic coefficients using
distinct ordinary sub-multisets, independently checks them by ordered
matrix expansion over distinct permutations, and builds sparse word lists.
The helper/probe files are quartic_charge_products.cuh and
quartic_charge_products_probe.cu. The job is queued, not yet passed.

weyl_fourform_quartic_bottom_probe.cu now implements the actual four-term
bottom A4 residual and the G3 constant inverse, with all allowed quartic
coordinates and eight initial source columns. The two cubic-linear
products use bounded exact FP64 scalar products, the intermediate Weyl
product uses four 15-bit limb products, and final arithmetic is checked
int64. Its source was compiled. The test is queued after the products
probe, not yet a successful map or certificate. No A4 completion claim.

## 21:25 UTC: actual bottom quartic pilot passes

The products probe passed214466560 independently checked coefficients.
Maximum absolute weight8, sparse support at most96, nonzeros9987584.
It checks both the distinct quadratic-submultiset convolution and an
independent distinct ordered-permutation matrix expansion, including
repeated charge indices. Wall0.45s. This is not a new sealed suite.

The actual bottom A4 pilot then passed8507752 residual coefficients on
all allowed quartic coordinates for its eight source columns. It exports
510136 padded coefficients,74011 nonzero, max276360, denominator1530900.
Wall0.79s. This validates the four product signs and the constant inverse
on this pilot, not on all source columns or higher levels.

A streaming full-bottom driver was compiled as
cuda/weyl_fourform_quartic_bottom_stream.cu. It loads all source chunks of
T_WF,0 and verifies on GPU that their denominators agree before using a
common product denominator. Source-column indexing is propagated through
both cubic products, both quadratic products and charge characters.
The stream runs128-column chunks, checks every residual, and exports a
separate normalized denominator per chunk. It reuses the loaded inputs
rather than relaunching a process and reloading all maps for every chunk.

A pilot128 followed by the full3025-column bottom map is queued behind
the current full cubic level1 memory check. No running job was cancelled.
The cubic bottom already passed full-size memcheck:422.06s, zero errors,
byte-identical to the ordinary bottom payload. The rest of cubic full-size
validation remains in progress; the audited checkpoint remains83.

## Finite closure also needs the unmaterialized cubic and quartic blocks

Do not silently identify the two explicit A3 blocks with every possible
order-three residual, or the explicit A4 block with every order-four
residual. The other positions require the following finite deduction.
Write E=D^2-w and R_n for its charge-degree-n part. Since w is a central
scalar polynomial and D is a polynomial matrix operator,

    D E - E D = D(D^2-w)-(D^2-w)D = 0.

If R_0 through R_(n-1) vanish, its degree-n part gives

    d R_n - R_n d = 0.

A constant residual block is zero by induction on source level whenever
all its target differentials are injective on constant vectors. At source
level0 the preceding-source term is absent. At each next level it is
zero by induction, so d R_n,i=0 and constant injectivity forces R_n,i=0.
This statement applies on the actual projected minimal source and target
spaces, not on an unprojected exceptional ambient fermion or Weyl space.

The complete residual inventory and closure order are:

| Order | Directly evaluated momentum-linear blocks | Constant blocks deduced by injectivity |
| --- | --- | --- |
|3| F-to-G:7 source positions; W-to-F:9 | G-to-F:8; F-to-W:9 |
|4| W-to-G:6 source positions | G-to-G:6; F-to-F:8; W-to-W:8 |
|5| none | F-to-G:5; W-to-F:7 |
|6| none | W-to-G:4 |

These reproduce the residual totals33,28,12,4 from the sealed grading
inventory. Orders>=7 have no allowed positions. Positions include the
terminal residual, not just the nonzero homotopy maps.

The earliest required constant-injective target differential is F1 or W1
at order3, not merely an ordinary high Koszul tail. The first two fermion
steps are covered by the full recovery-polynomial identities in the
finite fermion resolution proof, section4. The first two Weyl steps and
all later ones are covered by I_r P_r E_p d_r=I on im P_r in the sealed
constant Weyl lifting certificate. The G steps needed here start at G2
and have separate low/high Koszul constant inverses. Consequently no
exceptional projected first differential is being assumed injective on
a larger ambient space where it has a kernel.

Logical order: the verified equations through order2 imply the two
constant order3 blocks vanish; completed actual A3 equations then give
all R3=0; this implies the three constant order4 blocks vanish; completed
actual A4 equations give all R4=0; then deduce R5=0 and R6=0 successively.
The final artifact must bind these deductions to the actual lower-order
receipts and the indicated inverse identities. At this point it remains
a conditional proof route, not a completed closure certificate.
