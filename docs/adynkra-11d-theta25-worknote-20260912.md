# Theta-25 comparison worknote

This is exploratory work, not an additional certified suite. Suite 38
closes theta 26 at two derivatives. The all-level bound remains 2 through
16; the remaining potentially nonzero levels are theta 25 through 14.

## Finite character inventory

The source is Lambda^7 S, dimension 3,365,856. Its character decomposition
has 23 copies in total. The GPU inventory checks its dimension sum, all
simple Weyl reflections, and each product-character total.

Rather than evaluating billions of individual source/momentum pairs, it
first aggregates the source into an 8^5 weight histogram, then convolves
those multiplicities with symmetric momentum weights. All character
arithmetic is on the GPU with int64 accumulators.

The undressed, one-derivative, and two-derivative target classes have 7,
22, and 28 channels respectively, after subtracting the p^2 multiples.
For two derivatives the target is Sym^2_0 V tensor the 1408-dimensional
fermionic curvature module:

| Target irrep dimension | Channels |
| --- | ---: |
| 320 | 1 |
| 1760 | 2 |
| 1408 | 1 |
| 10240 | 5 |
| 45760 | 12 |
| 3520 | 1 |
| 28512 | 6 |

The inventory is not yet independently sealed. A constructive identity
does not require these counts as a completeness premise.

## Full ambient seed cache

Five degree-three operators descend from the two undressed theta-26
Weyl operators and the first three undressed four-form operators, followed
by the fixed P90 gamma-traceless projector. Their full-source primitive
divisors are `(540,540,12,12,60)`. Their maxima are
`(110880,20160,181440,181440,210)`.

The physical target is independently descended from the five active
omissions using 6 Q_C:

```
T25920 = 25920 F_C,fermion.
```

Its global integer divisor is 34560, and its normalized maximum is 10.
The target passes P90 T25920 = 90 T25920.

Cache `results/scalar_theta25_fermion_global_seed_v1/probe_report.json.operators.bin`:
header `TH25BAS4`, six uint64 divisors, source septuples `[3365856,7]`,
source XOR keys, active masks, then six int32 arrays `[55,3365856]`.
The first five are primitive operators; the sixth is T25920 / 34560.
This new cache has not yet passed independent sanitizer/replay certification.
Its printed zero ranks and fit fields are unused fields, not rank results.

## Direct two-derivative experiment

For each of the five seed operators A_i, test

```
p_e p_f A_i,
p_e A_i E_f + p_f A_i E_e,
A_i E_e E_f + A_i E_f E_e,
p_e A_i L_f + p_f A_i L_e.
```

E and L are the same covariant source operations as in the theta-26 work,
now acting on Lambda^7 S. These are symmetric derivative outputs; a
trace-free projection can be applied to a successful ambient formula
without altering p_e p_f F_C on the null cone.

On the first 128-source slice, 118 sources are constrained. The first
three families have ambient/restricted/augmented ranks 11/8/9. Adding
the mixed L family gives 15/11/11 at all three primes.

Equal modular ranks are not an exact identity. The initial rational
reconstruction failed its 700-million denominator gate. A broader
three-prime-checked convergent reconstruction is being tested. Exact
residual checking remains mandatory.

Also prepare a 256-source sample distributed across the entire source
catalog using stride 104729, rather than treating the first slice as
representative. Any candidate must ultimately pass the complete
constrained source. If a frozen representative fails, retain and test
the full affine solution space: failure of one representative does not
exclude cancellation by the sampled kernel.
