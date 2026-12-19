# Two-derivative theta-24 Weyl comparison

September 12, 2026.

## Scope and validation status

The exhaustive reduced-sector certificate passes 2,644,992 stored-support
coefficients on all 960,960 radical-degree-two source octets, with zero
residuals. Full memcheck, synccheck, and two byte-identical ordinary
replays pass. The ordinary pair took 5.218 seconds including file IO.
Receipts are in `results/scalar_theta24_two_derivative_weyl_v1/report.json`;
retrieval integrity is recorded separately by the session auditor.

The completeness of the reduction is proved in
`adynkra-11d-null-boost-support-reduction-20260912.md`. It is not an
inference from a favorable sample or from the number of projectors.

## Operator

Let A0,...,A4 be the primitive theta-25 fermion seeds and define
Wi=P540 Alt8(Q_R Ai), without primitive rescaling. Each Wi has
momentum degree four. Let E_e and L_e be the degree-one exterior
source operators defined in the one-derivative obstruction note.
The fixed, unreconstructed coefficients give

```
B0 = -10913362 W0 - 53504165 W1 - 59583843 W2 + 79168914 W3,

R_fe = p_f (p_e B0 - 1204308 W0 E_e - 454410 W0 L_e)
       + 23814 W0 E_e E_f.
```

Composition acts right to left. The target is constructed independently
from active omissions of the sealed physical fermion target:
T24=(9/2) F_C,W. The checked identity is

```
R_fe | C = 256505356800 p_f p_e T24.
```

Therefore the required ambient extension is

```
F2 = 2 / (9 * 256505356800) SymTr0(R).
```

This is polynomial of momentum degree six. Its only denominators are
constant integers. Derivative symmetrization and trace subtraction do
not change its constrained value because p squared is zero.
No derivative Cartan projection is needed in this final formula.
The Weyl projector P540 remains part of the definition of each Wi.

## Exhaustive finite test

At the pinned null momentum, the device constructs every source with
zero, one, or two radical factors, 1,156,870 in total. Catalog indices
are checked for uniqueness and constrained membership. It constructs
W0, B0, and the independently normalized target at all 44 determining
Weyl coordinates, then the W0 E0 cache. Forbidden gamma-mask source
keys are identically zero from signed-permutation support.

For every r=2 source it computes R00 minus the prescribed target.
The target mutation detects 1,873,536 nonzero residuals. Removing the
one-body contribution of L detects 2,330,496. Independent controls
compare the bitmask E action with the original sorted exterior action
and the compressed L sum with the direct 55*8*8-term derivation:
97,216 E action entries and 1,519 direct L sums, with 1,354 nonzero
one-body mutations in that independent control.

A separate scan checks all 891,702,240 r>=3 stored coefficients in
the six sealed theta-25 seeds. All vanish. This is a regression of the
boost convention and the upstream source support, not a replacement
for the general support proof.

## Arithmetic and computational boundary

The observed W0, B0, and W0 E0 cache maxima in the prototype are
199584000, 1944974500761600, and 2288563200 respectively.
Every cache conversion has a signed-64-bit range gate. Precombination
and final identity sums use signed 128-bit arithmetic. Even allowing
all cached values to reach the gated signed-64-bit maximum, the final
absolute sum is below 2^103: E has 64 terms of magnitude at most two,
L has at most 456 terms of magnitude at most 220, and the largest
fixed coefficient is below 2^38. The direct L control is smaller.
Raw projected seeds are bounded by 55*540*8*6*2^31 before combination,
so the precombination is also safely below the 128-bit limit.

All mathematical arithmetic is on the GPU. Host compilation, file IO,
process management, and provenance hashing remain CPU work.

## What this does not settle

Combined with the sealed four-form result, this closes the two-derivative
comparison through theta24. Theta23 through theta14
still require their own constructions. The all-level bound remains
2 <= d_min <= 16. This neither proves full off-shell irreducibility nor
changes the fixed physical target, gauge quotient, or locality class.
