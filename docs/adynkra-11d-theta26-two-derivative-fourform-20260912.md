# Two derivatives extend the theta-26 four-form comparison

September 12, 2026. Full-source identity, memory/race checks, and
ordinary byte-identical report and payload replays passed.

## Result and scope

An explicit degree-four ambient polynomial operator extends
`p tensor p tensor F_C` for the theta-26 four-form block. Together with
the sealed one-derivative obstruction, this makes TWO the minimum
dressing degree for this block. The global all-level minimum remains
bounded between two and sixteen.

This does not settle the theta-26 Weyl block or lower theta levels.
It does not add off-shell auxiliary fields, alter the constrained scalar
comparison, or turn a physical quotient into a local direct summand.

## Fixed formula

Use U0, U1, U2, E_e, L_e, and S as defined in the sealed theta-26
one-derivative obstruction proof. The source is `Lambda^6 S`.
Define the degree-four tensor

```
R_fe = p_f [
    206496 p_e U0 + 22176 p_e U1 - 152640 p_e U2
    - 140484 U0 E_e - 648 U0 L_e - 459 U0 E_e S
] + 1173 U0 E_e E_f.
```

Source composition acts from right to left. Let T_inner be twice the
mixed Lorentz Casimir coupling the inner vector index e to the four-form.
Let T_outer couple the outer vector index f to the inner vector and
four-form together, with the same factor-two convention. Set

```
P1 = T_inner^2 - 22 T_inner + 112,
P2 = T_outer^4 - 44 T_outer^3 + 596 T_outer^2 - 2464 T_outer.
```

These are constant Lorentz-equivariant tensor operators. Define

```
F2 = SymTr_0(P2 P1 R) / (85 * 3594240 * 864),
```

where SymTr_0 symmetrizes the two derivative indices and removes their
metric trace. Then, on C,

```
F2 = p tensor p tensor F_C.
```

The checker verifies the stronger, unsymmetrized identity

```
P2 P1 R = 85 * 3594240 * p tensor p tensor T864,
T864 = 864 F_C.
```

SymTr_0 leaves its right side unchanged because p squared is zero.
Consequently existence of the polynomial extension does not depend on
an unverified target-irrep classification or on assuming that a sampled
fit is global. The denominator is a nonzero constant, not a momentum
factor. The formula is polynomial on the entire mass-shell ring.

## Discovery was separated from validation

The exploratory two-derivative inventory suggests seven channels in the
15,400-dimensional Cartan sector. Seven sampled candidates and the target
had ranks 7, 7, and 7 at three primes. Rational reconstruction with two
primes, a third-prime check, and exact sample residuals determined the
coefficients above. The primitive raw integer coefficients were also
reconstructed on the device.

The early sample Gram bounds rejected some larger entries. Those runs
were not accepted. The final sample gate is 1,048,576, with an explicit
int64 accumulation bound; its actual maximum is 350,040. No result is
inferred from any run with a failed coefficient gate.

The final full-source checker contains the fixed coefficients. It does
not solve, fit, or use modular ranks to establish this identity.

## Full coverage

The independent target is the sealed T864 export, obtained by applying
Q_G to the upstream physical T216 target. It is not defined from R.
All 828,296 constrained source sextuples are checked, including inputs
with additional radical factors.

All 39,930 raw target tensor rows are represented. Exact signed-gamma
support groups source and target rows into 32 matching buckets. The
checker verifies 1,034,259,072 stored coefficients and covers the
structural zeros outside those buckets. The full unreduced coverage is
`39930 * 828296` component entries, not merely a selected-source test.

The identity has zero residuals. Changing the target coefficient by one
produces 7,762,944 nonzero residuals. The largest observed intermediate
absolute coefficient is 24,064,819,200.

Equality on the whole constrained fibre at the pinned nonzero null
momentum propagates by Spin covariance over the nonzero complex null
orbit. Polynomial homogeneity and the torsion-free target extend the
identity over the mass-shell module. The output may then be composed
with the explicit constant SymTr_0 projector as above.

## GPU implementation and exactness

All coefficient arithmetic and tensor operations are on the GPU.
Host work is compilation, orchestration, IO, hashing, and serialization.
The implementation does not materialize seven enormous projected
candidate matrices. It combines the fixed numerator first, then applies
the two sparse tensor polynomials to that single numerator.

The largest target generator row has seventeen signed entries. The
compressed row graph is checked to preserve the exact source-support
bucket before any sparse application. Dynamic overflow gates precede
every generator action and polynomial accumulation. No floating-point
approximation or unsigned-rank heuristic is used.

The source Casimir cache uses the exact exterior identity

```
S = -330 I + 2 sum_(i<j) B_ij,
B = sum_(a<b) eta_aa eta_bb Gamma_ab tensor Gamma_ab on Lambda^2 S.
```

B has at most sixteen outgoing spinor pairs per input pair. This replaces
1,980 derivation terms by at most 240 pair terms plus the diagonal.
A direct 1,980-term replay agrees on the diagnostic slice, while the
wrong diagonal control fails on 1,771 entries. The full cached Casimir
coefficient maximum is 668,160. Its ordinary and sanitizer outputs are
byte-identical.

The mixed L_e source operator is similarly separated into its one-body
composition and two-body cross terms. On a spinor pair u wedge v, those
cross terms are

```
sum_(a<b) eta_aa eta_bb [
  (L_eab u) wedge (Gamma_ab v)
  + (Gamma_ab u) wedge (L_eab v)
],
L_eab = sum_q p^q Gamma_(e q a b).
```

There are at most sixteen output pairs. Six one-body terms and fifteen
pair positions therefore need at most 246 terms per source sextuple,
instead of 1,980. Sorting signs, repeated-index annihilation, and source
support shifts are checked explicitly.

The right source actions can leave C, so the E and E S caches are built
on the FULL ambient source, not only on constrained inputs.

## Receipts

- `results/scalar_theta26_source_casimir_cache_v1`
- `results/scalar_theta26_two_derivative_fourform_v1`

The cache is a replayed dependency, not an extra mathematical suite.
Full ordinary, memcheck, and racecheck reports and payloads agree.
The two ordinary runs together took 5.875 seconds, including
host orchestration and IO. Sanitizer instrumentation takes longer and
is not a measure of ordinary arithmetic throughput.
