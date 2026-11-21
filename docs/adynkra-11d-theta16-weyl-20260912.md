# Two-derivative theta-16 Weyl comparison

September 12, 2026.

The full determining-sector identity passes 279,552 modular checks,
zero residuals, full memcheck and synccheck, and matching ordinary
replays. The ordinary pair took 0.634 seconds including file IO.
The independent frozen check passes 1,024 new sources without refitting.
Receipt: `results/scalar_theta16_weyl_v1/report.json`.
This is a constrained comparison, not full off-shell irreducibility.

## Polynomial formula

TH17BAS2 supplies 56 degree-seven fermion seeds Ai. Let
Wi=P540 Alt16(Q_R Ai)/di, using the top-coordinate divisors in TH16TOP2.
The used divisors are d0=7200 and d1=3600. The independent target is
T16=14*T17=(21/32) F_C, with no primitive rescaling.

```
BEE = -78186101 W0 + 262442887 W1
c = 7631579831293440
R_fe = BEE E_e E_f
R_fe | C = c p_f p_e T16
F2 = 32/(21c) SymTr0(R)
```

All other coefficient families vanish. Composition acts right to left.
The degree-ten map has constant rational denominators and no inverse
momenta. Frozen vector:
`results/scalar_theta16_two_derivative_probe_v1/family1_order1_report.json.fit.bin`.

## Completeness and exactness

Lambda^16 S has a 14,657-element r<=2 prefix and 14,400 r=2 inputs.
Degree ten gives output weight r+2, exceeding the dressed Weyl maximum
four for r>=3. The 44 independent transverse Weyl coordinates and
their exact gamma-mask support determine the r=2 output. The separate
null-boost support lemma and covariance prove the identity throughout
the punctured complex null cone, without an unsaturated-origin claim.

All seeds are GPU-gated below 2^40 and frozen coefficients below 2^118.
Seven distinct GPU-verified primes have product greater than 2^206.
Using E weight sum 512, L weight sum 424160, and EE weight sum 262144,

```
56 * 2^118 * 2^40 * (1 + 512 + 424160 + 262144)
+ 2^158 < 2^185.
```

Thus the modular zero check forces exact integer zero. Seeds are
reduced modulo p before multiplication. All modular products and
source-action accumulations safely fit signed 64 bits. The final run
uses fixed coefficients and does not fit or reconstruct.

The target mutation detects 26,496 coefficients. Independent controls
check 82,944 E terms and 324 uncompressed L sums, with 219 one-body
mutations. The identity has no L family, so its L mutation count is
correctly zero and that final loop is skipped. Independent frozen
mutation count: 1,853. Fitting ranks: 2,2,2 at each recorded prime.

The widened TH16TOP2 exporter passed full sanitizer and replay gates.
An earlier prototype omitted half the divisor-grid columns and failed
its packing bound; it was rejected and corrected before sealing.
Every final kernel has checked zero shared-memory use. Sanitizers
supplement unique-output and atomic-write ownership reasoning.
All mathematics runs on the GPU; the host compiles, orchestrates,
serializes, transfers files, and hashes provenance.
