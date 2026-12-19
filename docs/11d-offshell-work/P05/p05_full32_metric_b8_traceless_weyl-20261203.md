# Literal transverse Weyl transport for the traceless top map

**Result.** Signed weight transport opens four previously capped types, adding 12 genuine columns without replaying the 76-column [sealed input](p05_full32_metric_b8_traceless_slices-20261203.md). The resulting characteristic-zero top rank is at least **34** after joining the scalar block and at least **36** with the two trace-subtracted controls. The full-sector membership question for the corrected residual is still open.

## Transport and controls

The 58 queried transverse weights, and their contravariant pairing partners, lie over 11 dominant (B_4) representatives at fixed doubled boost four. For each chart row and each weight, keep a separate packet. Its cubic-plus-spectator source (q_w) is transported by the literal spin matrix (g_w); its exterior test is a covector and is transported by ((Lambda^8 g_w)^{-T}). For each packet the actual intertwiners obey (A(g_wq_w)=g_wA(q_w)). Thus transporting both sides preserves its scalar read. Different packets sharing a dominant weight reuse the word basis, not their component values.

The spin representatives for adjacent transverse plane exchanges are ((Gamma_a-Gamma_c)(Gamma_b-Gamma_d)/2); a plane sign flip is the product of one plane gamma and the unused transverse gamma. The checker binds all seven representatives to their literal vector conjugations and their adapted monomial spin actions. In the exterior covector transformation the monomial scales are reciprocated and exterior ordering signs are applied. The fixed traceless polarization is unchanged by these transverse operations. The right read applies the contravariant reversal **after** transport and uses the full highest norm of each copy. Nonextremal words still carry the full tensor until the last boost-lowering crossing, then contract the compact polarization.

Both transport and inverse were checked on all 428 packets. On saved (41000) rows 7 and 14, the standard route and alternate representatives differing by a dominant-weight stabilizer both reproduce **33147** and **26787** modulo 65521. No full saved column was replayed.

## New blocks under the existing caps

| Type | New pairs | Abstract Gram work | Right literal moves | Exterior moves |
|:--|--:|--:|--:|--:|
| 41110 | 1 | 4363983 | 430756 | 1147782 |
| 32200 | 1 | 3978604 | 273132 | 1482984 |
| 32110 | 8 | 8761549 | 1859932 | 14092142 |
| 41111 | 2 | 12532847 | 1105634 | 3258438 |

The control plus one-copy pilot took 3.09 s, at 163,905,536 bytes peak RSS. The single sequential continuation took 21.94 s, at 186,925,056 bytes peak RSS. All original work caps were retained. Seven unresolved types, totaling 29 pairings, still hit the abstract Gram preflight cap: (42111,42110,32221,32220,32211,32210,32111). None went to literal descent in this run.

## Joined chart and limits

The union is 88 actual traceless columns across 19 complete matched types. The two trace-subtracted controls still add two directions modulo 65521. The following rank tests use the corrected residual, with (Jr=0).

| Columns | Top rank mod 65521 | Diagonal rank | Diagonal-preserving image | Augmented by (r) |
|:--|--:|--:|--:|--:|
| Traceless plus scalar | 34 | 6 | 28 | 35 |
| Traceless plus scalar and controls | 36 | 6 | 30 | 37 |

Selected top minors are 13540 and 57905. They certify lower bounds, not equality in characteristic zero. In particular neither the modular augmented rank difference nor the unsuccessful preflights are an exclusion.

[Receipt](p05_full32_metric_b8_traceless_weyl-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_b8_traceless_weyl.py).
