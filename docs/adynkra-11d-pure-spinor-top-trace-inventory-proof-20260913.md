# Exact exterior inventory around the minimal top cohomology

The v2 producer independently constructs the five simple raising matrices
by source scatter and verifies them by target gather with explicit exterior
permutation signs. It computes modular ranks over F_65521 and exports
primitive rationally reconstructed integer kernel vectors. Exact integer
residuals vanish, and the exported free-column submatrix is diagonal with
nonzero entries. Thus modular rank lower bounds and independent integer
kernel lower bounds agree over Q. This is not an inference from two primes.

The simple B5 spinor raising maps have coefficient +1 in the canonical
binary spinor basis. For the first four roots they change (-,+) to (+,-);
the last changes the last negative sign to positive. Their exterior action
includes the reordering sign. All source and target weight bases are complete
GPU meet-in-the-middle enumerations, not sampled masks.

For lambda degrees 6,7,8 the compatible theta degrees are 10,9,8. Using the
coordinate-ring irrep inventory in equation 2.5 of
https://arxiv.org/html/0912.1814v2 as a declared source premise, the exact
exterior multiplicities are:

| lambda | theta | p | columns | rows | rank | nullity |
| --- | --- | --- | --- | --- | --- | --- |
| 6 | 10 | 0 | 0 | 0 | 0 | 0 |
| 6 | 10 | 1 | 7 | 10 | 7 | 0 |
| 6 | 10 | 2 | 364 | 718 | 363 | 1 |
| 6 | 10 | 3 | 1052 | 2486 | 1052 | 0 |
| 7 | 9 | 0,1 | 0 | 0 | 0 | 0 |
| 7 | 9 | 2 | 1 | 0 | 0 | 1 |
| 7 | 9 | 3 | 28 | 41 | 26 | 2 |
| 8 | 8 | 0,1,2,3 | 0 | 0 | 0 | 0 |
| 8 | 8 | 4 | 1 | 0 | 0 | 1 |

Here p labels (0,p,0,0,n-2p). This reproduces singlet dimensions 1,3,1.
The desired (02003) exterior highest vector is the single theta mask65919,
coefficient1, in the canonical basis. The outgoing (04000) highest vector
is mask255, coefficient1. Both follow from complete one-dimensional weight
spaces with all five simple-root target spaces empty.

No differential rank, invariant top tensor, trace normalization or general
coordinate functional has yet been established by this inventory alone.
Those are subsequent gates. No irreducibility claim is made.

Arithmetic bounds: matrix entries have absolute value at most32. Reconstructed
coefficients have absolute value at most180 times10^9, with at most2048
columns; exact residuals fit signed64. Modular products use signed64, then
reduce modulo65521. Reconstruction failure, bound overflow, assembly residual
or kernel residual makes the report fail. Full-rank modules need no rational
reconstruction. The changed-zero-vector controls test each nonzero column.

Memcheck, synccheck, normal and replay all pass with identical payloads.
Scientific basis, assembly, rank and residual arithmetic runs on GPU. Host
work comprises orchestration, compilation and receipt I/O/hashing.
