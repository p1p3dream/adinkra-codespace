# The theta-14 constrained Weyl target is zero

September 12, 2026.

The exact GPU zero certificate passes all 120 determining source
elements, 288 structurally allowed Weyl coefficients, independent
coverage counts, and 288 unit-coefficient mutations. Full memcheck,
synccheck, and matching ordinary replays pass. The ordinary pair took
0.396 seconds including file IO. Receipt:
`results/scalar_theta14_zero_weyl_v1/report.json`.

## Claim and proof

The independently descended target is

```
T14 = 16 T15 = (3/8) F_C.
```

Its Weyl part is identically zero on the constrained source over the
punctured null cone. Consequently the zero ambient operator extends
this block, undressed or with two derivatives. This is not a failed
nonzero fit and is not an off-shell irreducibility statement.

At exterior degree eighteen the r<=2 prefix consists solely of the
120 r=2 inputs: Lambda^2 E tensor Lambda^16 A. Every constrained input
with r>=3 is killed by the physical comparison. Equivalently, the
undressed degree-nine Weyl target has output boost weight r, whose
maximum is two, so covariance excludes every r>=3 coefficient.

The 36 transverse off-diagonal Weyl coordinates and eight independent
diagonal coordinates determine the r=2 target. The sealed TH14TOP2
export checks their exact signed-gamma support and preserves the raw
physical target with divisor one. Its P540 eigencondition is checked.
All structurally allowed target coefficients are zero. The remaining
coordinates follow from the Weyl trace relation and checked support.
The dedicated verifier independently recomputes source indices and
coverage, checks bucket/source agreement, and evaluates a unit target
mutation at every tested coefficient. It does not solve or fit.

Thus the entire constrained fibre target is zero. Lorentz covariance
extends this to the nonzero complex null cone. No inference from a
repeated-irrep inventory is needed, and no origin-fibre rank assertion
is added. The nonzero theta-14 four-form comparison is separate.

All arithmetic is exact GPU integer arithmetic with checked 40-bit
input bounds. Every final kernel has checked zero shared-memory use,
with unique-output or atomic counter ownership. The host compiles,
orchestrates, transfers and serializes files, and hashes provenance.
