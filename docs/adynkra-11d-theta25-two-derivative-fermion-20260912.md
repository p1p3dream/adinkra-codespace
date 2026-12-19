# Two-derivative theta-25 fermionic comparison

## Status and scope

The full frozen identity has passed its exploratory global run on all
3,226,288 constrained source septuples, with 11,711,425,440 independent
coefficients checked and zero residuals. The separate seed and E-cache
exports have passed full memcheck, full synccheck, and matching ordinary
replays. The final full-source memory and synchronization checks and both ordinary
replays now pass. The ordinary pair took 128.544 seconds combined,
including host IO. Suite 39 passes the local retrieval audit.

This constructs a degree-five polynomial ambient extension of two
momentum derivatives of the theta-25 constrained fermionic comparison.
Together with the preceding blocks, two derivatives work through theta
25. Theta 24 through 14 remain unfinished. The all-level bound is still
2 through 16. This does not add off-shell closure or strengthen the
previously stated physical-quotient irreducibility category.

## Primitive source operators and physical target

Let W0,W1 be the undressed degree-three Weyl operators from the theta-26
export in suite 38. Let U0,U1,U2 be the first three undressed degree-two
four-form operators from the theta-26 export. Let P90 be the fixed
90-times gamma-traceless fermionic curvature projector. Define

```
A0 = P90 Alt_7[6 Q_C,R W0] / 540,
A1 = P90 Alt_7[6 Q_C,R W1] / 540,
A2 = P90 Alt_7[6 Q_C,G U0] / 12,
A3 = P90 Alt_7[6 Q_C,G U1] / 12,
A4 = P90 Alt_7[6 Q_C,G U2] / 60.
```

Here the R and G subscripts select the Weyl and four-form terms of the
fixed curvature arrow, not newly fitted supersymmetry coefficients.
The full ambient export checks these primitive normalizations and the
signed Clifford support on every source septuple.

Independently descend T864 from the five active omissions:

```
T25920 = 5 * 6 * 864 F_C = 25920 F_C,
T = T25920 / 34560 = (3/4) F_C.
```

The physical target passes P90 T25920 = 90 T25920. Its normalized maximum
coefficient is 10. No ambient candidate is used to define this target.

## Fixed degree-five formula

On Lambda^7 S use the same covariant source operators as the preceding
certificates:

```
E_e = D(Gamma_lower_e) D(slash p),
L_e = sum_(a<b) eta_aa eta_bb
      D(p^q Gamma_lower_eqab) D(Gamma_lower_ab).
```

The rightmost source operation acts first. Define three linear
combinations of the five degree-three operators:

```
B0 = 4260616310400 A0 - 57096994534800 A1
     - 391151448468 A2 + 5013958254228 A3 + 21789606508560 A4,

BE = -638618251810 A0 + 4822956848380 A1 - 227591248500 A2,

BL = -115014853800 A0 + 528503896800 A1 - 3567065040 A2.
```

Set

```
R_ef = p_e p_f B0
       + p_e BE E_f + p_f BE E_e
       + 4564129275 A0 (E_e E_f + E_f E_e)
       + p_e BL L_f + p_f BL L_e.
```

The verified global identity is

```
R_ef |_C = 96394410288000 p_e p_f T.
```

Consequently the desired ambient extension is

```
F2_ef = [4 / (3 * 96394410288000)] SymTr_0(R)_ef.
```

The formula is manifestly symmetric in e,f. Trace removal on the two
vector indices leaves the right-hand side unchanged because p^2=0.
Gamma-tracelessness is inherited from every A_i. All denominators are
constant rationals, never inverse momentum components.

## Discovery is not the certificate

The original 128-source test left the target outside the first fifteen
seed combinations. Adding the five mixed L combinations produced equal
restricted and augmented modular ranks. A wider 256-source test increased
that common rank from 11 to 12. This ruled out treating the first slice
as a complete rank certificate.

Two-prime int64 reconstruction was insufficient. Four distinct primes,
with device primality checks and int128 CRT/reconstruction, recovered the
fixed rational solution. Exact residuals then vanished on all 246
constrained sources in that wider sample. A separately distributed
512-source check, with 496 constrained sources, passed without refitting.
Finally the frozen formula passed every constrained source septuple.

The final verifier hardcodes the displayed integer coefficients. It does
not run a fit, choose a null-space representative, or assume that the
sampled operator family is complete. If a representative had failed the
global check, the entire sampled affine solution space would have remained
to be tested; that failure would not have been a complete-class no-go.

## Full coverage and optimization

- 3,226,288 constrained septuples in the 3,365,856-dimensional source.
- 66 unordered derivative pairs and 55 curl-index pairs.
- 11,711,425,440 independent stored-support coefficients.
- All ordered derivative pairs follow from explicit symmetry.
- The remaining spinor entries vanish by the checked XOR support rules.
- 24,585,120 nonzero target-coefficient mutation entries.
- Zero residuals in the full exploratory run.

The full ambient A0 E cache contains 2,036,342,880 int32 coefficients.
Its maximum absolute value is 1,552,320. Source E metadata is built once
per source block and reused across tensor rows. The fixed B0,BE,BL
combinations are formed before the expensive source operations, reducing
three repeated operator loads to one. Their observed absolute maxima are

```
160103793512678400,
14873337825192000,
2745416710713600.
```

L uses a seven-term one-body contribution and at most 21 times 16
pair contributions, rather than the direct 55 times 49 expansion.
The final verifier also compares the compressed and direct L action on
32 distributed sources across all 605 derivative/curl rows, with a
one-body-removal negative control. The final validation checks 19,360 such coefficients with zero mismatches
and 416 nonzero one-body-removal controls.

The precombined arrays pass int64 range gates. Final sums use int128 on
the GPU. Even a conservative bound using int64 array maxima, at most
343 mixed terms with coefficients bounded by 220, and int32 E-cache
values is below 2^104, safely inside signed int128. Host work is artifact
IO, compilation, orchestration, resource inspection, and hashing.

## Concurrency and sanitizer scope

Every launched kernel is checked with cudaFuncGetAttributes to require
zero static shared memory; every launch supplies zero dynamic shared
memory. This is an enforced gate, not an assumption based on source text.

Global writes are either owned by a unique thread/output slot or use
atomic counters. Atomic list allocation supplies distinct list slots.
Successive producer/consumer kernels run in the same default stream.
The cache writes each coefficient once. The verifier only reads the
frozen coefficient arrays and accumulates atomic diagnostics.

Full-source memcheck and full-source synccheck are required, followed by
two ordinary byte-identical replays. This differs from the earlier full
racecheck receipts: racecheck detects on-chip shared-memory hazards, not
global-memory races. Running it longer would not replace the global-write
ownership argument. Its scope is described in the [NVIDIA Compute
Sanitizer manual](https://docs.nvidia.com/compute-sanitizer/ComputeSanitizer/index.html#racecheck-tool).

GPU int128 compilation is supported on the Linux toolchain used here;
see the [CUDA language extensions](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html).

## Global mathematical scope

The source constraint and all displayed operators are Lorentz covariant
and homogeneous. Complete equality on the pinned nonzero null fiber
therefore propagates over the nonzero null orbit with the same
punctured-cone scope as the preceding comparison certificates. No new
statement about the origin fiber or an unconstrained off-shell target
is introduced.
