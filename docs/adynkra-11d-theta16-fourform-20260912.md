# Two-derivative theta-16 four-form comparison

September 12, 2026.

The full determining-sector identity passes 526,848 modular checks,
zero residuals, full memcheck and synccheck, and matching ordinary
replays. The ordinary pair took 0.679 seconds including file IO.
The independent frozen check passes 1,024 new sources without refitting.
Receipt: `results/scalar_theta16_fourform_v1/report.json`.
This is a constrained comparison, not full off-shell irreducibility.

## Polynomial formula

TH17BAS2 supplies 56 degree-seven fermion seeds Ai. Let
Gi=Alt16(Q_G Ai)/di, using the top-coordinate divisors in TH16TOP2.
The used divisors are d0=176 and d1=d2=88. The independent target is
T16=14*T17=(21/32) F_C, with divisor one.

```
BEE = 81634549124 G0 - 132946280299 G1 - 181443884193 G2
c = 352907331604439040
R_fe = BEE E_e E_f
R_fe | C = c p_f p_e T16
F2 = 32/(21c) SymTr0(R)
```

All other coefficient families vanish. Composition acts right to left.
The degree-nine map has only constant rational denominators. Frozen:
`results/scalar_theta16_two_derivative_probe_v1/family0_order1_report.json.fit.bin`.

## Completeness and exactness

For Lambda^16 S, polynomial degree nine gives output weight r+1;
the dressed four-form maximum is three, so r>=3 vanishes. The 14,400
r=2 sources and 84 transverse G_(0ijk) coordinates, with exact
checked gamma-mask support, exhaust the constrained fibre identity.
The 14,657-element r<=2 catalog suffices for intermediates. The
null-boost support lemma and covariance propagate the identity over
the punctured null cone. No unsaturated-origin statement follows.

The same device-gated 40-bit seed bound, 118-bit coefficient bound,
and explicit residual bound below 2^185 as in the theta-16 Weyl proof
apply. Seven distinct primes with product above 2^206 force exact
integer zero. All modular products reduce seed values first and fit
signed 64 bits. The final verifier performs no fitting.

The target mutation detects 67,200 coefficients. Independent controls
check 179,200 E terms and 700 uncompressed L sums, with 640 one-body
mutations. The identity has no L contribution, so its L mutation count
is correctly zero and the final L loop is skipped. Independent frozen
mutation count: 4,936. Fitting ranks: 3,3,3 at each recorded prime.

The sealed TH16TOP2 export and the final verifier pass their full
sanitizers and replay gates. Every final kernel has checked zero
shared-memory use, with unique-output and atomic-write ownership.
All mathematical arithmetic runs on the GPU. Compilation, process
control, IO, serialization, and provenance hashing remain host work.
