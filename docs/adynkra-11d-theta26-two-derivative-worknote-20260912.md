## Superseding validation checkpoint

The full identity and source cache described below have now passed their
memory/race checks and exact replays. Suite 37 seals the constructive
result. See `adynkra-11d-theta26-two-derivative-fourform-20260912.md`.
The remainder records the exploratory chronology and its original gates.

# Theta-26 two-derivative worknote

September 12, 2026. Exploratory, not a global identity certificate.

The sealed one-derivative obstruction leaves the dressing bound 2 through
16. The local and remote session audits contain 36 suites.

The next target is `Sym^2_0 V tensor Lambda^4 V`, with candidate irreps
15400, 4290, 1430, and 330. Reusing the sealed source character histograms
gives degree-four minus degree-two channel counts 7, 3, 2, and 1.
The seven-dimensional 15400 Cartan sector is the immediate experiment.

Let M0 through M5 be the six raw one-derivative operators in the sealed
theta-26 proof, before applying its projector P1. The new raw candidates
are `p_f M0_e` through `p_f M5_e`, together with `U0 E_e E_f`.

Apply `P1=T_inner^2-22 T_inner+112`, then

```
P2=T_outer^4-44 T_outer^3+596 T_outer^2-2464 T_outer.
```

The predicted outer eigenvalues on `V tensor 3003` are -4, 0, 8, 14, 22.
Its fifth-degree annihilating polynomial vanishes on all tested columns.
P1 and P2 have normalization factors 160 and 22464 on their intended
Cartan sectors. Their product is 3594240.

At 128 deterministic source sextuples, 118 constrained, the projected
seven candidates have ambient and constrained rank seven. Appending the
projected physical target also gives rank seven, at three primes.
Two-prime rational reconstruction, a third-prime check, and exact sample
residuals yield the fixed raw relation

```
P2 P1 [
  p_f (206496 p_e U0 + 22176 p_e U1 - 152640 p_e U2
       - 140484 U0 E_e - 648 U0 L_e - 459 U0 E_e S)
  + 1173 U0 E_e E_f
] = 85 P2 P1 [p_f p_e T864].
```

This is a SAMPLE identity only. The forthcoming global check must compare
the left side directly against `85 * 3594240 * p_f p_e T864` on every
constrained source input. It must not infer globality from the fitted rank.

The initial Gram safety gates of 65536 and 262144 rejected real larger
coefficients. Those runs were invalid for rank conclusions. The final
sample probe uses 1048576, with the full signed-int64 accumulation bound
checked statically. All gates pass; the largest normalized coefficient is
350040. The reconstructed sample common denominator is 358020, with
zero exact residuals. All raw coefficients above were reconstructed on
the device, not rounded or inferred from floating-point fits.

## Global-check optimization prepared

A cache now stores U0 E_e and U0 E_e S on the full ambient source at the
pinned momentum. It is not yet a sealed dependency.

The source Casimir is evaluated using

```
S = -330 I + 2 sum_(i<j) B_ij,
B = sum_(a<b) eta_aa eta_bb Gamma_ab tensor Gamma_ab on Lambda^2 S.
```

The device compresses B to at most sixteen outgoing spinor pairs per
input pair. This reduces the source action from 1980 terms to at most
240 pair terms plus the diagonal contribution. A direct 1980-term
sample replay agrees exactly; its diagonal mutation triggers 1771
nonzero checks. The full cached Casimir coefficient maximum is 668160.

Remote cache:
`results/scalar_theta26_source_casimir_cache_probe_v1/cache.bin`.
Header `TH26ECE0`, followed by int64 entry count 118947840, then two
int32 arrays of that length, E followed by E S. Entry order is
`(derivative_index * 330 + fourform_row) * 32768 + source_bucket_slot`.
The source catalogs and inverse bucket map are in the sealed theta-26
operator export. Do not treat the new cache as certified until its own
memory/race and exact replay checks pass.
