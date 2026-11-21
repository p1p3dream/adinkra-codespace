# Remaining quadratic block: W-to-G

Worknote, September 12, 2026. The full prototype is implemented and queued, but no W-to-G A2 certificate exists yet.

There are seven momentum-linear H_i maps from W_i to G_(i+1), i0..6.
Verify quadratic residuals at source levels0..7; the source7 condition
is terminal. G8 and G9 are absent, so source levels8 and9 are zero by
the fixed grading.

The equation is

    d_G H_i + H_(i-1) d_W = -q_FG,i q_WF,i.

The scalar composition uses the already exported FGCHAIN1 coefficients
V[(G,F,a)] and WFCHAIN1 coefficients C[(F,b),source]. In rotated fermion
coordinates its common Clifford bilinear factor is

    xi^T C S_(Gmask xor sourceFirst xor sourcePair xor {a} xor {b}) xi.

The sign is word_sign(Gmask xor {a},sourceXor xor {b}). Sum the swapped
a,b term only when a!=b. The intermediate fermion index does not occur
in this sign, so a single exact matrix product with rows(G,a) and
columns(source,b) computes the raw scalar products. Use all66 quadratic
momentum monomials and the full symmetric-bilinear table from suite75.
There is no translation term in this off-diagonal block.

H_(i-1)d_W is formed from exterior deletion in the source first factor,
with eta_b sign(U,b), and the previous H coefficient at momentum a;
add the swapped contribution for a!=b. Its bilinear factor is the same.
The source projector may be removed in this composition only using
H_(i-1)P_(i-1)=H_(i-1) and the previous Weyl differential factorization.

IMPORTANT: W-to-G H_i is linear in momentum, so constant-degree
injectivity is NOT a uniqueness argument here. Source factorization
instead follows because every chosen lifting operator acts linearly on
the target polynomial coordinates only, independently of source columns.
It therefore preserves R_i P_i=R_i. All projections preserve the source
XOR mask, so the scalar charge-factor compression respects that argument.

## First quadratic four-form lift

Reuse the actual parity-block K and integer polynomial h exported in
FGCHAIN1 by suite72. Do not import only the favorable witness result.
For the new actual residual Y, compute Z=h(K)Y and explicitly verify

    K Z=1404 Y,
    h(K)=-K^3+30K^2-305K+1200.

The parity blocks are classified by Q=Gmask xor {a} xor {b}; each has
size at most39, and the Clifford bilinear within one block is always
C S_(Q xor sourceXor). Thus the same block inverse applies without an
extra charge expansion. There are21780 quadratic four-form coordinates.

Use the exact lift signs in `fermion_fourform_susy_chain.cu`:
for source G1 form J and surviving momentum b, sum over removed
polynomial axis a, with previous=J xor {a}, and factor

    sign(previous,a) * (low ? 1 : eta_a) * (1+(a==b)).

For low J of degree3, a is outside J. For high J of degree5, a is inside.
The block is Q=J xor {b}, and its(a,b) row is read from the parity lookup.
The first lift denominator is1404 times the residual denominator.

## Later lifts

For H_i with i>=1, use the same contraction on the actual quadratic
residual at G_i. Divide the low branch by i+9 and the high branch by i+6.
A common denominator can use(i+9)(i+6), multiplying the low numerator
by i+6 and the high numerator by i+9. Normalize exactly afterwards.

These conventions are pinned by the existing G4SEEDH1 differential:
low wedge carries no eta; high contraction carries eta. Do not insert
an extra eta in the low adjoint. Verify d_G H_i against the actual
DStep array, including both momentum permutations and the terminal i7.

## GPU layout

Stream source columns, retaining the previous entire H matrix on the GPU.
Use a first residual pass to obtain a common gcd, then recompute, lift,
and verify in a second pass. FG entries are bounded by2000, WF entries
by8000000, and the inner dimension is at most462, so the absolute sum
of FP64 integer products is below2^53. Use checked int64 for all further
operations and denominator normalization.

The full H matrices are relatively small here. A checked dense int32
payload is acceptable; sparse export is optional, not a prerequisite.
Queue this prototype behind the running W-to-W seal using the existing
GPU lock. It does not consume the new W-to-W matrices, so it can run
while their retrieval audits and transfer proceed on the host.

## Inputs and offsets

FGCHAIN1: denominators at88; nc at152; nr at184; gm at224;
fm at20288; scalar W at38768. W occupies8*627*462*11 int64 values.
After W: sizes2048 int32, masks2048*39 int32, axisA and axisB the same,
K2048*39*39 int32, h2048*39*39 int64.

WFCHAIN1: ten denominators at80, coefficient arrays at160, stage l size
C(11,l+2)^2*11*55 int32.
GWCLOSE1: full symmetry table2048 int32 at120.
G4SEEDH1: DStep array at32832,8*2048*11 records of4 bytes.

Prototype: `cuda/weyl_fourform_quadratic_homotopy.cu`.
Remote launcher578119, queued behind the W-to-W seal.
The runtime has complete coefficient, Fischer-image, terminal, checked
normalization, and int32 round-trip gates. Add custom shared-memory
attribute checks and full sanitizer/replay sealing only after the
ordinary prototype passes. Do not claim full arity-two closure yet.
