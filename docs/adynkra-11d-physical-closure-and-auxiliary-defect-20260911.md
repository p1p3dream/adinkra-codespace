# Physical closure replay and the actual component closure defect

September 11, 2026.

## Corrected starting point

The previous update overstated what was missing. The repository already had all
32 on-shell supercharge maps in `src/eleven_dimensional_linear_susy.rs` and the
report `results/adynkra_11d_linear_light_cone_susy.json`. The new work is an exact
GPU replay in the newly pinned component representative basis, followed by a
calculation before imposing Euler equations. It is not a first discovery of
the known on-shell transformation laws.

The historical source uses the linearized component laws discussed in
[Cioroianu, Diaconu and Sararu](https://arxiv.org/abs/0903.0259).
Its source and report are copied into the physical-closure receipt directory.

## 1. All physical supercharges now joined

At `p=(1,1,0,...,0)`, use the explicit `583 x 256` representatives from
`adynkra-11d-null-physical-graviton-arrow-20260911.md`.
The GPU constructs BF_alpha and FB_alpha on `128 bosons | 128 fermions`.
The integer payload stores BF and six times FB. The reverse coefficients are
gravity `-1/2` and flux `1/6`, in the frozen real momentum convention.
The metric arrow is exactly the previously exported real numerator. Restoring
its overall i is a fermion-basis rephasing, with the inverse phase on FB.

All 528 unordered charge pairs satisfy

```
BF_a FB_b + BF_b FB_a = 2 (C slash(p))_ab I_B
FB_a BF_b + FB_b BF_a = 2 (C slash(p))_ab I_F.
```

There are 8,650,752 checked entries in each parity block and zero residuals.
Every reverse ambient vector is reconstructed exactly from the physical fermion
representatives. The three-form BF block and both gravity/flux FB blocks are
included. Flipping the flux sign produces 1,344 bosonic and 39,424 fermionic
closure residuals in the full negative control.

The translation bilinear has rank 16 at three primes. Its characteristic-zero
rank is also 16: slash squared is zero, while anticommuting slash with Gamma^0
gives an invertible scalar. Hence im slash = ker slash, each of dimension 16.
Multiplication by invertible C preserves rank.

### Fixed-momentum irreducibility follows without another huge matrix

Choose a 16-dimensional nondegenerate subspace of this symmetric rank-16
translation form over C. The corresponding supercharges represent Cl_16(C).
This algebra is Mat_256(C). Its unital action on the 256-dimensional physical
fiber is nonzero, hence injective by simplicity, hence the full matrix algebra
by dimension. The physical fiber is therefore irreducible as this complex
Clifford module. No explicit 65,536-unknown intertwiner is needed to prove that.

This recovers known **on-shell, fixed-momentum** irreducibility in the actual
component basis. It does not prove off-shell scalar-superfield irreducibility.

Receipt: `results/physical_null_susy_closure_v1/report.json`.
Payload: `NULLSUS1`, then int32 BF[32,128,128], six_FB[32,128,128], and
translation_bilinear[32,32], all row-major and little-endian.

## 2. Gauge quotient before equations of motion

Now keep all component potentials modulo gauge, without their Euler equations:

```
B_old = h_55 + A_120,       F_old = psi_320.
```

The gauge choice sets every time-index potential component to zero. At p_0=1,
the quotient coordinates and projection of any variation are explicit. For
i,j,k=1,...,10, write p_i=delta_i1:

```
pi_h(delta h)_ij = delta h_ij - p_i delta h_0j
                  - p_j delta h_0i + p_i p_j delta h_00
pi_A(delta A)_ijk = delta A_ijk - p_i delta A_0jk
                   + p_j delta A_0ik - p_k delta A_0ij
pi_psi(delta psi)_i = delta psi_i - p_i delta psi_0.
```

The covariant component formulas induce maps on this quotient. A pure gravitino
gauge variation changes h and A only by gauge. A pure metric gauge variation
changes psi by p_mu times a spinor; a pure three-form gauge variation has zero
field strength. Thus changing representative does not alter the induced maps.

Let R_B and R_F embed the physical representatives in this quotient. The device
checks both full intertwining equations against the already certified maps:

```
BF_old R_F = R_B BF_physical
FB_old R_B = R_F FB_physical.
```

All bosonic closure blocks, for all 528 charge pairs and all 175 coordinates,
still vanish modulo gauge. The fermionic closure blocks do not.

## 3. Exact fermionic defect kernel: 128, not 320

For each of the 32 individual supercharges form the integer matrix

```
D_alpha = 2 (six_FB_alpha) BF_alpha - 12 B_alpha,alpha I_320.
```

These are six times the diagonal closure defects. Define the small exact Gram
certificate

```
G_F = sum_alpha transpose(D_alpha) D_alpha.
```

All entries are rational integers. Over R, ker G_F is exactly the common kernel
of the D_alpha, and this equality descends to Q. Three-prime ranks give the
lower bound rank G_F >= 192. The physical intertwining equations show that all
D_alpha annihilate the injected 128-dimensional physical space, giving the
upper bound rank G_F <= 320-128=192. Therefore rank is exactly 192 over Q.

The common kernel of all diagonal defects is exactly im R_F. The complete
off-diagonal family also vanishes there, by the physical intertwining and full
physical closure certificate. Thus the common kernel of **all** fermionic
closure defects is exactly the physical 128-dimensional space.

This is not a rank extrapolation or a claim based only on individual failures.

## 4. Supersymmetry preservation recovers the bosonic Euler sector

Let L_F be the coordinate selector with L_F R_F=I. To keep fermions in the
closure kernel, a boson must obey, for every alpha,

```
M_alpha b = 0,
M_alpha = (I - R_F L_F) (six_FB_alpha).
```

The device constructs the exact Gram G_B=sum transpose(M_alpha) M_alpha.
It has rank 47 at all three primes. The joined 128-dimensional physical boson
space is in its kernel, so the exact characteristic-zero rank is 175-128=47.
Its kernel is precisely im R_B, carrying 44+84 states.

Consequently, within these unextended component transformation laws, imposing
closure and preserving the resulting space under all supercharges recovers
the on-shell physical module. It does not produce an off-shell completion.

Receipt: `results/null_offshell_closure_defect_v1/report.json`.
Payload: `NULLDEF1`, followed by int64 G_F[320,320] and G_B[175,175], row-major.
The GPU uses integer tiled products and modular elimination; the host only
schedules work, copies results, and seals artifacts.

## 5. A necessary test for an auxiliary extension

Freeze the old-to-old component maps and write a proposed enlarged odd operator
in old/auxiliary blocks:

```
Qtilde_alpha = [ Q_alpha  L_alpha ]
               [ M_alpha N_alpha ].
```

Its old-old closure requires

```
C_alpha,beta + L_alpha M_beta + L_beta M_alpha = 0.
```

For the old fermion block, the intermediate auxiliary space in L M is bosonic.
Each diagonal factorization therefore has rank at most the number of auxiliary
bosonic gauge-quotient coordinates. The device finds a three-prime rank lower
bound of 145 for each of the first sixteen diagonal defects. Hence this setup
requires **at least 145 auxiliary bosonic coordinates**. This is a necessary
lower bound, not an auxiliary construction or a sharp all-charge minimum.

Adding a 1760-dimensional fermion channel alone cannot cancel these old fermion
closure defects. It may participate in a larger tower, but bosonic correction
channels and their maps are indispensable. If the old-old laws are changed,
the defects must be recomputed; this frozen-block factorization bound must not
be presented as a universal no-go.

For comparison, the established four-off-shell-supercharge construction adds
201 bosonic and 56 fermionic auxiliary components and uses a reduced symmetry
group. It is a useful next benchmark, not a solution with all 32 supercharges.
[Becker, Butter, Linch and Sengupta](https://arxiv.org/abs/2101.11671).

## Verification scope

The numerical replays cover every stated entry. Full memory checks accompany
the physical closure suite. Race instrumentation there uses three representative
charge pairs over all matrix tiles; it is explicitly not the full 528-pair
race-instrumented run. Sanitizer completion is recorded in the retrieval audit,
not inferred from the existence of a report file.
