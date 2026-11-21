# The compatible 496 seed does not factor the pinned old fermion defect

September 13, 2026. Exact bounded negative result.

## Result

The seven-column degree-one curl system has coefficient rank 7 and
augmented rank 8. Thus no coefficients in the tested span satisfy

```
S(l,m)=w I-S(f,b)
```

for the fixed injections

```
l0=L1, l3=6L1+5L2, l4=33L1-75L2,
```

with the original b,f pinned. The scalar plus three-form plus four-form
seed has dimension 496. Repeating proportional copies of these same
injections does not enlarge this coefficient span.

The earlier 1408 lower-fermion witness still solves original bosonic
compatibility. It does not, by itself, repair the old fermionic block.
This gate identifies that exact next failure rather than treating the
bosonic identity as near-complete closure.

## Tested maps and normalization

The seven m channels are the gauge-invariant degree-one curl contractions:
one scalar channel and three channels each for the three-form and
four-form. They use the same fully antisymmetric wedge, one-contraction
and two-contraction gamma conventions as the previous curl protocol.
This is not restricted to m factoring through the Euler equation.

The producer tests the ordinary 320-coordinate gravitino gauge quotient
at timelike p, not the Lorentz gamma-traceless 320. Its integer target is

```
12 B I-S(f6,b)=6*(w I-S(f,b)).
```

Therefore any positive coefficient vector would have represented 6m.
The factor of six has no effect on the inconsistency result.

## Why the negative certificate is exact

The coefficient and augmented ranks agree over all three pinned primes.
Independent elimination verifies the selected 7x7 coefficient minors
and 8x8 augmented minors directly from the integer sample entries.
A nonzero augmented minor modulo a prime certifies a nonzero integer
minor, so these eight rows already prove inconsistency in characteristic
zero. No sampled-rank upper bound or extrapolation is needed: there are
only seven coefficient columns.

The report correctly records zero full relation entries. There is no
candidate or column-kernel vector to verify, since the seven columns are
independent and the target lies outside their span. The compact augmented
minor is the negative certificate, not an unperformed exhaustive residual
check. All seven full product matrices are nevertheless generated, and
independent int64 checks cover the old target and every new product.

## Scope and remaining choices

This excludes the explicit fixed 496 injection ratios with the pinned old
f and the seven stated curl maps. It does not exclude changing f, adding
nonproportional compatible injection channels, additional lower fermion
representations, changed gauge structure, or constrained/nonfree source
modules outside the independent-input architecture.

The already constructed theta-level source embeddings are not a proof
that the fixed 496 target laws define a scalar-U subquotient. A common
supersymmetry source join remains necessary. The next target gate must
change an explicit premise of this failed system, rather than rerunning
it with more proportional auxiliary copies.

## Receipt

Both-host seal:
`results/constrained_construction_curl496_v1/sealed_report.json`

SHA256:
`42613ef094ebb73bebb008c552dd6754a9e2f3b93cf8b51b00d155467eb8f349`

Independent int64 dots: 262144, zero failures.
Modes: normal 0.373s, memcheck 0.927s, synccheck 0.786s, replay 0.361s.
All four reports and payloads agree. All 26 input/artifact bindings were
verified after retrieval. No GPU job remains queued by this task.
