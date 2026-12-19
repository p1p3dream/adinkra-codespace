# Two-derivative theta-14 four-form comparison

September 12, 2026.

The full GPU certificate passes 4,704 modular checks with zero residuals,
full memcheck and synccheck, and matching ordinary replays. The ordinary
pair took 0.430 seconds including file IO. A separately ordered frozen
check covers all 120 source elements without fitting. Receipt:
`results/scalar_theta14_fourform_v1/report.json`.
This is the last nonzero block in the fixed constrained comparison,
not a full off-shell irreducibility theorem.

## Polynomial formula

TH15BAS2 supplies 112 degree-eight fermion seeds Ai. Set

```
G0 = Alt18(Q_G A0) / 1103978760
T14 = 16 T15 = (3/8) F_C
BEE = 96 G0
c = 784
R_fe = BEE E_e E_f
R_fe | C = c p_f p_e T14
F2 = 8/(3c) SymTr0(R)
```

The divisor is the exact primitive top-coordinate divisor recorded in
TH14TOP2. All other coefficient families vanish. Composition acts
right to left. The degree-ten ambient map has constant rational
denominators and no inverse momentum. Frozen vector:
`results/scalar_theta14_two_derivative_probe_v1/family0_order1_report.json.fit.bin`.

## Completeness and deterministic arithmetic

Lambda^18 S has exactly 120 r<=2 source elements, all at r=2. Degree ten
gives output weight r+1, exceeding the dressed four-form maximum three
for r>=3. The 84 transverse G_(0ijk) coordinates and checked signed-gamma
support exhaust the top output. The null-boost lemma therefore makes
the finite check complete on the constrained fibre, and covariance
propagates it over the punctured null cone. The Weyl target is separately
certified zero. No origin-fibre rank claim is made.

All seed coefficients are GPU-gated below 2^40 and frozen coefficients
below 2^118. Seven distinct GPU-verified primes have product above
2^206. The explicit integer bound is

```
112 * 2^118 * 2^40 * (1 + 648 + 540540 + 419904)
+ 2^158 < 2^186.
```

Zero residues force exact integer zero. Modular products first reduce
seed values, and all source-action sums fit signed 64 bits. The final
run neither fits nor reconstructs and skips the unused L identity loop.

Target mutation detects 672 coefficients. Independent controls check
232,956 E terms and 719 direct uncompressed L sums; all 719 detect the
one-body mutation. The identity has no L term, so its L mutation count
is correctly zero. The independent frozen check detects 672 target
mutations. Fitting ranks are 1,1,1 at each recorded prime.

The TH14TOP2 helper passes full sanitizer and replay gates. Every final
kernel has checked zero shared-memory use, with unique-output and
atomic-write ownership. All mathematics runs on the GPU. Host work is
compilation, process control, IO, serialization, and integrity hashing.
