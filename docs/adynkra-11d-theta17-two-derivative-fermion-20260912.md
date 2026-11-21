# Two-derivative theta-17 fermion comparison

September 12, 2026.

## Result and scope

The final GPU verifier passes 4,233,600 modular checks with zero
residuals, full memcheck and synccheck, and two identical ordinary
replays. The ordinary pair took 2.108 seconds including file IO.
The independent 1,024-source frozen check also passes without refitting.
The receipt is `results/scalar_theta17_two_derivative_fermion_v1/report.json`.
This extends the fixed constrained comparison, not an off-shell
supergravity formulation or full off-shell irreducibility theorem.

## Seeds and target normalization

The full TH18BOS1 export supplies 28 primitive Weyl operators and 28
primitive four-form operators. The degree-seven Ai are their
P90 Alt15(6 Q_C) descendants, divided by the full primitive divisors
recorded in TH17BAS2. For the used seeds, d0=d1=d2=540,
d28=d29=d30=60, and d35=300. These are full-tensor normalizations,
not top-coordinate normalizations.

The independent target descends from T18=(9/8) F_C with thirteen
active omissions and the factor six. Its primitive divisor is 1872:
T17=(3/64) F_C. Its P90 eigencondition is checked independently.
TH17BAS2 stores all 69,136 r<=2 sources and all curl rows, with signed-64
coefficients and a strict device-checked 40-bit bound.

## Explicit identity

```
BEE = -80807805392379002 A0
    + 488248677793413503 A1
    + 627073708253433309 A2
    + 140341886866189041 A28
    - 1566735582986664123 A29
    - 517590463169071809 A30
    - 131160734551980144 A35
c = 108367493708062049461862400
R_fe = BEE E_e E_f
R_fe | C = c p_f p_e T17
F2 = 64/(3c) SymTr0(R)
```

All B0, BE, BL, and unlisted BEE coefficients vanish. Composition
acts right to left. The degree-nine map uses only constant rational
denominators, no inverse momentum. The canonical frozen vector is
`results/scalar_theta17_two_derivative_probe_v1/order1_report.json.fit.bin`,
with four groups of 56 coefficients and c, header TH17FW12.

## Completeness and deterministic arithmetic

For Lambda^15 S, degree nine gives output boost weight r+3/2.
The dressed fermion maximum is 7/2, hence r>=3 vanishes. The
null-boost support lemma reduces the constrained identity to all
67,200 r=2 source elements and nine transverse curl coordinates with
exact spinor-mask support. This gives 604,800 determining coefficients.
Covariance propagates the identity over the punctured null cone.
No unsaturated-origin statement is added.

The final verifier checks seven distinct primes, each prime on device:

```
1000000007, 1000000009, 998244353, 1004535809,
469762049, 985661441, 943718401.
```

A four-limb product check proves their product exceeds 2^206. Every
seed coefficient is below 2^40 and frozen coefficient below 2^118.
The E absolute-weight sum is at most 450, L at most 371250, and EE
at most 202500. Thus each integer residual is bounded by

```
56 * 2^118 * 2^40 * (1 + 450 + 371250 + 202500)
+ 2^158 < 2^185.
```

Seven zero residues force exact integer zero. Seed values are reduced
modulo p before multiplication, keeping all modular products safely
in signed 64 bits. The final verifier never reconstructs or refits.
Zero coefficient families skip precombination work, and the unused
L family skips its final identity source-action loop.

Target mutation detects 534,352 coefficients. The identity uses no L,
so its L mutation count is correctly zero. Independent controls still
check 259,200 E terms and 1,152 uncompressed L sums, with 1,131
nonzero one-body mutations. The independent frozen check detects
8,081 target mutations. Fitting ranks are 7,7,7 at all recorded primes.
All final kernels have checked zero shared-memory use; full-source
sanitizers supplement unique-output and atomic-write ownership.

## Rejected implementation attempts

The first exporter rejected 71,936 coefficients outside signed-32
storage. Widening to TH17BAS2 fixes storage without changing the
mathematical operators or normalization. The full widened export is
sealed with clean sanitizers and matching replays.

The first 225-column fitter exhausted GPU local scratch allocation.
Its output is rejected, not interpreted as a mathematical residual.
Large elimination matrices now use explicit GPU workspaces rather than
per-thread automatic arrays, with immediate launch-error checks.
The corrected fit and the independent full identity both pass.

All mathematical arithmetic runs on the GPU. CPU work is compilation,
process control, IO, serialization, and provenance hashing.
