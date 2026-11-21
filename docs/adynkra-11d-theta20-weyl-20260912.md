# Two-derivative theta-20 weyl comparison

September 12, 2026.

## Status and scope

The corrected full determining-sector comparison passes 2,644,992
coefficients with zero residuals. Its independent 1,024-source frozen
check also passes. Full memcheck, synccheck, and two byte-identical ordinary replays pass.
The ordinary pair took 1.211 seconds including file IO. Local and
remote session-index audits are recorded separately.
This is a polynomial extension of the fixed constrained comparison,
not full 11D off-shell irreducibility. Theta19 through theta14 remain.

## Seeds and frozen formula

Let Ai be the 14 primitive theta-21 fermion operators in TH21BAS1.
Define Xi by P540 Alt12(Q_R Ai), divided respectively by

```
2400,600,120,120,1200,600,3600,1080,4320,10800,3600,10800,2160,10800
```

These are the TH20TOP1 determining-coordinate normalizers. They are
constant rational rescalings of covariant full-tensor operators, not
claims about full-tensor primitive gcds.

Set BL=sum l_i Xi and BEE=sum u_i Xi. Unlisted coefficients vanish.

| i | l_i | u_i |
|---|---:|---:|
| 0 | -5608820898856415232 | -2269031392003460680 |
| 1 | 9085859265046118400 | 3211784131412155651 |
| 2 | 0 | -71666952723651879 |
| 7 | 0 | -2635562642865921072 |
| 8 | 0 | 57980165161079107584 |

```
c = 3398508462037874245632
R_fe = p_f BL L_e + BEE E_e E_f.
R_fe | C = c p_f p_e T20.
F2 = 8/(15c) SymTr0(R).
```

Only constant rational denominators occur; there is no inverse momentum.

## Controls

The target mutation detects 1,873,536 nonzero coefficients. Omitting
the one-body part of L detects 2,368,128. Independent sorted exterior
actions check 52,272 E entries. A direct uncompressed mixed action
checks 363 L sums, including 304 nonzero one-body mutation
controls. The independent frozen sample detects 1,946 target mutations.

## Globality and arithmetic

The source is Lambda^12 S. Its r<=2 cache contains 1,032,668 sources,
of which 960,960 have r=2. Both fixed targets are T20=(15/8) F_C:
ten active omissions descend the independently normalized theta-21
target (3/16) F_C. No fit defines these physical targets.

The null-boost support theorem forces all r>=3 coefficients to vanish.
On r=2, both derivative factors are the positive null direction and the
curvature lies in its highest-boost-weight target space. The displayed
44 Weyl or 84 four-form coordinates therefore determine the whole
comparison. The signed-permutation gamma masks supply structural zeros
for every omitted source-key/target-coordinate pair. Covariance
propagates the fibre identity over the punctured complex null cone.
No unsaturated-origin or full off-shell conclusion is added.

The final verifier loads frozen signed-128 coefficients without fitting.
A device preflight computes a conservative absolute-sum bound using
signed-32 input bounds, 14 seeds, 144 E terms of size at most two,
and 12 one-body L terms plus 66 pairs with at most 16 coefficients of
size at most 220. It rejects unless the complete bound is below 2^125.
All precombinations and final sums use signed-128 arithmetic. The two
zero coefficient blocks are explicitly gated and omitted from the
kernel work and cache allocation. This level does not need modular
residual arithmetic.

The exploratory fit and independent frozen sample use eight-prime
reconstruction or bounded modular checks. These do not substitute for
the final exhaustive integer comparison. The first new full-verifier
prototype had an incorrect loop limit and was rejected with an illegal
memory access. The corrected limit is 12+66*16=1068; the source now
derives both action counts from K=12 and asserts them at compilation.
No failed prototype receipt is accepted.

All mathematical arithmetic is on the GPU. Compilation, process
management, file IO, and provenance hashing remain host work.
