# Two-derivative theta-24 four-form comparison

## Status and boundary

The fixed identity passes every constrained source octet:
10,322,390 sources and 7,026,304,200 stored-support coefficients, with zero
residuals. The final source-operation controls, full-source memcheck,
full-source synccheck, and two byte-identical ordinary replays all pass.
The ordinary pair took 141.829 seconds including host IO. Both input
exports also pass their sanitizer and exact-replay checks; their local
retrieval audits pass. Final suite retrieval integrity is recorded in
`results/scalar_theta24_two_derivative_fourform_v1/retrieval_audit.json`
and the session certificate index, separately from this mathematical note.

This is a degree-five polynomial ambient extension of two derivatives of
the theta-24 four-form comparison. The theta-24 Weyl block and theta 23
through 14 remain unresolved. The all-level dressing bound remains
2 <= d_min <= 16. This does not prove off-shell closure, alter the source
constraint, or strengthen the existing saturated physical-quotient result.

## Exact operator and normalization

Use the five primitive theta-25 fermionic operators A0 through A4 defined
in `adynkra-11d-theta25-two-derivative-fermion-20260912.md`. Let Q_G be the
fixed curl-to-four-form curvature arrow. On Lambda^8 S define

```
G0 = Alt_8 Q_G A0 / 8,
G1 = Alt_8 Q_G A1 / 8,
G2 = Alt_8 Q_G A2 / 24,
G3 = Alt_8 Q_G A3 / 24,
G4 = Alt_8 Q_G A4 / 48.
```

The global seed export checks these primitive divisors. Each operator
has momentum degree three. The independent physical target comes from
six active omissions of the previously normalized physical target:

```
T25 = (3/4) F_C,fermion,
T24 = 6 * (3/4) F_C,G = (9/2) F_C,G.
```

This target is not defined from the fitted ambient candidate. Its maximum
absolute coefficient is 72.

For the exterior action D of a spinor endomorphism, set

```
E_e = D(Gamma_lower_e) D(slash p),
L_e = sum_(a<b) eta_aa eta_bb
      D(p^q Gamma_lower_eqab) D(Gamma_lower_ab).
```

The rightmost source operation acts first. Define

```
B0 = -5986346320 G0 + 39940161184 G1 - 4478964336 G2,
BE = -8817364535 G0 + 53548756646 G1 - 4585673169 G2,
BL = -26943840 G0,

R_ef = p_e p_f B0 + p_e BE E_f + p_f BE E_e
       + 2240460 G0 (E_e E_f + E_f E_e)
       + p_e BL L_f + p_f BL L_e.
```

The full-source exploratory identity is

```
R_ef |_C = 5520493440 p_e p_f T24.
```

Consequently the candidate extension is

```
F2_ef = [2 / (9 * 5520493440)] SymTr_0(R)_ef.
```

The expression is symmetric in e,f. Removing its derivative-index trace
does not change the right side on p squared = 0. All denominators are
constant rationals. No inverse momentum component occurs.

## Discovery and independent checks

A 256-source sample contained 247 constrained sources. Across the three
reported rank primes, the ambient, restricted, and target-augmented ranks
were 12, 8, and 8. Four-prime reconstruction and an exact residual check
produced the displayed coefficients. A separately distributed 512-source
sample contained 505 constrained sources and passed with zero residuals
without refitting.

Neither the samples nor the character inventory is used as a completeness
claim. The final verifier hardcodes the integer coefficients and tests
that fixed construction globally. Failure of one representative would
not have excluded the entire affine solution family.

## Full coverage and exact arithmetic

The ambient source has 10,518,300 octets, of which 10,322,390 lie in the
pinned constrained source. All 330 four-form rows and 66 unordered
momentum-index pairs are covered. Other ordered pairs follow by explicit
symmetry. Signed Clifford XOR support determines the unique allowed
source-key block for each tensor row; entries outside it vanish
structurally. Source transformations and seed generation check this
support, rather than inferring zeros from a favorable sample.

The full exploratory run reports:

- 7,026,304,200 support coefficients checked, zero residuals.
- 25,659,648 nonzero target-coefficient mutation entries.
- Maximum compressed two-body list length 16.
- Combined B0, BE, BL maxima 20,823,546,044,160;
  2,628,371,592,000; and 640,185,638,400.

The full ambient G0 E cache contains 1,903,165,440 allocated int32 cells,
with 1,193,105,160 actual support entries and maximum absolute value
696,960. Padding is not counted as source coverage. The full ambient
cache is necessary because a source operation can leave C before the
whole expression is restricted back to C.

E uses 64 elementary terms. L uses eight one-body terms and at most
28 times 16 two-body terms, instead of 55 times 64 direct terms. The final
verifier additionally compares the compressed L action with the direct
expansion on 32 distributed sources and all compatible tensor rows,
including a one-body-removal negative control. The final-code ordinary
preflight checks 3,404 such coefficients, with zero discrepancies and
298 nonzero one-body-removal controls.

Precombinations and arithmetic bounds are computed using device int128.
For the final sums, the conservative absolute-sum bound is

```
max(B0) + 256 max(BE) + 200640 max(BL)
+ 256 * 2240460 * INT32_MAX + 5520493440 max(T24)
= 1360846840847650560 < INT64_MAX.
```

The gate justifies exact int64 final arithmetic, including every partial
sum. It uses the entire int32 range for the cache, not merely the observed
maximum. It is checked on the device before verification.

Source transformations are generated once per source tile and reused
across compatible target rows. The first exhaustive run was observed at
100 percent GPU utilization and about 14 GiB VRAM. This is an observation,
not a claim of constant saturation or globally optimal kernels. Host work
is compilation, orchestration, artifact IO, hashing, and resource checks.

## Certificate scope

Every launched kernel in the final path is required at runtime to have
zero static shared memory; dynamic shared allocation is zero. Writes use
unique output ownership, exclusive compare-swap pairs, or atomic list
allocation and statistics. Producer and consumer kernels are ordered in
the default stream. Full-source memcheck, full-source synccheck, and two
byte-identical ordinary replays are required. These are not described as
full racecheck receipts. See the sanitizer-scope discussion in the
preceding theta-25 proof.

All displayed operations and the constrained source are Lorentz covariant
and homogeneous. A complete identity on the pinned nonzero null fiber
therefore extends over its nonzero null orbit. No claim about an
unconstrained off-shell target or a new origin-fiber identification is
introduced.
