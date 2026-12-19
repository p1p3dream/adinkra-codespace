# Two-derivative theta-15 fermion comparison

September 12, 2026.

The full GPU certificate passes 120,960 modular checks, zero residuals,
full memcheck and synccheck, and matching ordinary replays. The ordinary
pair took 0.643 seconds including file IO. Its independent 1,024-source
frozen check passes without refitting. Receipt:
`results/scalar_theta15_two_derivative_fermion_v1/report.json`.
This is a constrained comparison, not full off-shell irreducibility.

## Fixed identity and normalization

TH16BOS2 supplies 56 primitive operators in each bosonic curvature
family. TH15BAS2 defines 112 degree-eight fermion seeds Ai by primitive
P90 Alt17(6 Q_C) descent. For the two used seeds, d0=d1=17820.
These are full-tensor primitive normalizations. The independent target
has fifteen active omissions and divisor 2520:

```
T15 = (15 * 6 / 2520) T16 = (3/128) F_C
BEE = -2893601 A0 + 10216027 A1
c = 3256911594668160
R_fe = BEE E_e E_f
R_fe | C = c p_f p_e T15
F2 = 128/(3c) SymTr0(R)
```

All other coefficients vanish. Composition acts right to left. The
ambient map has degree ten and only constant rational denominators.
Frozen vector: `results/scalar_theta15_two_derivative_probe_v1/order1_report.json.fit.bin`.
It has four groups of 112 coefficients and c, header TH15FW12.

## Complete fibre check and exact arithmetic

For Lambda^17 S, the r<=2 prefix has 1,936 elements: sixteen at r=1
and 1,920 at r=2. Degree ten gives output weight r+3/2, so r>=3 exceeds
the dressed fermion maximum 7/2. The 1,920 r=2 sources and all nine
transverse curl coordinates, with checked spinor-mask support, exhaust
the constrained identity by the null-boost lemma. Covariance transports
it over the punctured null cone. No origin-fibre rank claim follows.

Signed-64 seed coefficients are gated below 2^40 and frozen coefficients
below 2^118. Seven distinct GPU-verified primes have product above
2^206. The explicit integer residual bound is

```
112 * 2^118 * 2^40 * (1 + 578 + 480590 + 334084)
+ 2^158 < 2^186.
```

The terms bound the identity, E, L, and EE action weights respectively.
Seven zero residues therefore force exact integer zero. Seed values
are reduced modulo p before multiplication. All modular products and
source-action accumulators safely fit signed 64 bits. The final run
has no fitting step and skips the unused L identity loop.

Target mutation detects 16,944 coefficients. Independent controls
check 332,928 E terms and 1,152 uncompressed L sums, with 1,121
one-body mutations. The identity uses no L, hence its L mutation count
is correctly zero. The independent frozen mutation count is 9,037.
Fitting ranks are 2,2,2 at each recorded rank-check prime. Elimination
matrices use explicit GPU workspaces, not large per-thread arrays.

The TH15BAS2 export passes full sanitizers and exact replays. All final
kernels have checked zero shared-memory use. Full-source sanitizers
supplement unique-output and atomic-write ownership. All mathematics
runs on the GPU; compilation, orchestration, IO, serialization, and
provenance hashing remain host work.
