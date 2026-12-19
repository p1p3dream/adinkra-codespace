# Two-derivative theta-20 fourform comparison

September 12, 2026.

## Status and scope

The corrected full determining-sector comparison passes 5,042,688
coefficients with zero residuals. Its independent 1,024-source frozen
check also passes. Full memcheck, synccheck, and two byte-identical ordinary replays pass.
The ordinary pair took 1.356 seconds including file IO. Local and
remote session-index audits are recorded separately.
This is a polynomial extension of the fixed constrained comparison,
not full 11D off-shell irreducibility. Theta19 through theta14 remain.

## Seeds and frozen formula

Let Ai be the 14 primitive theta-21 fermion operators in TH21BAS1.
Define Xi by Alt12(Q_G Ai), divided respectively by

```
40,40,8,8,40,40,40,24,12,12,12,24,12,24
```

These are the TH20TOP1 determining-coordinate normalizers. They are
constant rational rescalings of covariant full-tensor operators, not
claims about full-tensor primitive gcds.

Set BL=sum l_i Xi and BEE=sum u_i Xi. Unlisted coefficients vanish.

| i | l_i | u_i |
|---|---:|---:|
| 0 | 6527242445804 | 302366983690 |
| 1 | -8866833520994 | -444789382555 |
| 2 | -47704975402086 | -1991687242185 |
| 7 | 178005073824 | -4201008300 |

```
c = 2077373040279552
R_fe = p_f BL L_e + BEE E_e E_f.
R_fe | C = c p_f p_e T20.
F2 = 8/(15c) SymTr0(R).
```

Only constant rational denominators occur; there is no inverse momentum.

## Controls

The target mutation detects 4,276,608 nonzero coefficients. Omitting
the one-body part of L detects 4,833,920. Independent sorted exterior
actions check 95,184 E entries. A direct uncompressed mixed action
checks 661 L sums, including 622 nonzero one-body mutation
controls. The independent frozen sample detects 4,719 target mutations.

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
