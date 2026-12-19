# First F-to-G cubic correction worknote

September12,20:18 UTC. This is an evolving derivation, not a sealed proof.
The one-orbit pilot passed. The complete187-orbit prototype is running.

## Total-complex signs

Write A1_i=(-1)^i q_i, A2_i=H_i, A3_i=(-1)^i T_i.
On source F_i, the cubic equation is

    d_G T_i - T_(i-1) d_F =
       q_FG,i+1 H_FF,i - H_GG,i q_FG,i - H_WG,i q_FW,i.

Indeed the three A1/A2 products have respective total signs
(-1)^(i+1),(-1)^i,(-1)^i. Thus the displayed right side is their negative
after extracting(-1)^i. At i0 there is no previous-map term.
T0:F0 -> G2 is constant; its residual takes values in G1 and is linear
in momentum. The target is therefore already in the ordinary Koszul
tails: low-form inverse denominator9, high-form inverse denominator6.
There is no new exceptional Fischer inversion at this step.

## One universal charge convolution

For a canonical triple(a,b,c), target character K and
beta=a xor b xor c xor rho(K), define

    f(o,K,X) = [xi_a xi_b xi_c]
       (xi^t C S_(K xor X) xi)(xi^t C S_X e_beta).

The coefficient is formed by assigning each distinct index of the
triple to the linear factor, then taking the exact quadratic coefficient
of the remaining multiset. If all three indices coincide there is one
assignment, not three. Ordinary monomial conventions require no divided
powers or factorial conversions.

For a residual component with G1 mask J and momentum axis a,
K=J xor {a}, not merely J. For a constant T0 component with G2 mask N,
K=N. When the differential relates them, N=J xor {a}; the permitted beta
agrees. Omitting the momentum-axis character would be an incorrect join.

Using the pinned scalar arrays V for qFG, HFF_T for the Fierz basis
b_T=xi^t C S_T^-1 xi, HGG and HWG, the three products are:

1. qFG1 HFF0:
   sum_T ws(K,T)ws(T,T) f(o,K,K xor T)
   times the scalar matrix product V1(axis) HFF_T.
2. HGG0 qFG0:
   sum_L HGG(J,L) V0(L,I,axis) f(o,K,L xor {axis}).
3. HWG0 qFW0:
   -2 sum_B HWG(J,I|B,axis) ws(B,I) f(o,K,I xor B).

The third formula uses the already proved HWG P_W=HWG and
qFW=-2 P_W M. It does not discard the source projector without that join.
All three charge polynomials have the finite-group covariance required
by the sealed cubic reconstruction certificate. Product covariance
follows from the incoming maps; the momentum character is included as
above. The coefficient beta is therefore sufficient for every monomial,
and all187 canonical coefficients determine the full tensor.

## Implementation and checks

`fermion_fourform_cubic_bottom_probe.cu` reads actual sealed A1/A2
coefficients. It forms all528 V1 HFF_T products with batched cuBLAS,
then contracts sparse exact cubic weights. The GPU computes the common
HFF denominator and scales its input coefficients. Every scaled HFF
entry is bounded by10^7 and every V1 entry by2000, giving the exact FP64
product bound165*10^7*2000=3.3*10^12<2^53. Integer-valued finite outputs
are checked before conversion. All subsequent sums, products and common
denominators use checked signed64-bit arithmetic.

The device reconstructs R0, computes T0 by the two target Koszul
inverses, and checks every residual coefficient in all11 momentum axes
and every G1/F0 component. It also checks T0 Pi2=T0 on all ambient F0
columns using the actual P90 matrix. Denominator/content reduction is
GPU-resident. Export is an int64 coefficient array indexed by canonical
orbit, G2 component and ambient F0 form component. The spinor row is
reconstructed using the separate cubic transport certificate.

The prototype is not sanitized or sealed. The full187-orbit run must
pass before any complete-bottom-block claim. Five further F-to-G cubic
positions and the terminal source levels remain after this bottom map;
W-to-F cubic and W-to-G quartic are separate unfinished blocks.

## All-level extension and first diagnostic

The complete bottom run passes all187 orbits,70935645 residual entries,
5317345 source-projection entries, denominator8100, maximum numerator17120.
Ordinary prototype wall time0.75s. It is not separately sealed.

The all-level extension has six maps T_i:F_i -> G_(i+2), i0..5, and
terminal residual i6. Later endpoints vanish by the certified grading.
The first extension attempt failed the level1 identity without overflow.
The diagnostic found the imported rotated deletion sign was off by one:
for source form degree r=i+2, the pinned map uses
(-1)^(r-1) Gamma^a = (-1)^(i+1) Gamma^a, not(-1)^i Gamma^a.
The correction is being rerun; no failed prototype is a certificate.

The previous-map term in R_i is +T_(i-1)d_F,i. After removing the
source projector using the previously checked factorization, its scalar
coefficient is (-1)^(i+1) eta_a s_{a}(beta) times the recorded previous
coefficient on source I minus a. The spinor row index is transported by
the actual pinned Gamma_a, not inferred from XOR shifts alone.
