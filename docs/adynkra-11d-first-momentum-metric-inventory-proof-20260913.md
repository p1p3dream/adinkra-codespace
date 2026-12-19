# First-momentum metric comparison: finite inventory and scope

Input W'=V tensor Sym^2(V) has dimension 726. The derivative vector and
symmetric metric indices are independent. All Hom spaces below are
Spin(11,C)-equivariant; the real Clifford convention is complexified.
Let Gamma=C[lambda]/(lambda C Gamma^a lambda), with lambda degree one,
and let k=lambda^alpha partial_theta^alpha.

| Hom from W' to | Ambient | Ideal | Quotient |
|---|---:|---:|---:|
| Sym^3(S) tensor Exterior^5(S) | 49 | 17 | 32 |
| Sym^2(S) tensor Exterior^6(S) | 22 | 3 | 19 |
| S tensor Exterior^7(S) | 5 | 0 | 5 |
| Exterior^8(S) | 0 | 0 | 0 |

The ideal at lambda degree two is V and at degree three is V tensor S.
These use the degree-two and degree-three exact sequences of the bound
pure-spinor resolution, not an assumption of independence in higher degrees.
All spaces are at total internal degree eight. The previously bound minimal
resolution has no generator at degree eight. Thus this Koszul strand has no
homology. Taking Hom from W' is exact in the finite-dimensional semisimple
Lorentz category. The gauge image therefore has dimension 19-5+0=14;
the closed target also has dimension 14. This is a prediction using the
resolution premise, not a newly measured differential rank.

## Exact device calculation

Use doubled B5 weights, spinor weights all sign vectors and vector weights
zero and +/-2e_i. Enumerate all exterior subsets and symmetric monomials.
Check histogram totals and simple Weyl reflections for 15 characters.
An independent exterior-product dynamic program through degree eight gives
116643 matching histogram coefficients at degrees 2,5,6,7,8. The signed
3840-term Weyl denominator sum gives multiplicities
[49,17,22,3,5,0,6,1,1,1,1]. The last five check End(W')=6 and the invariant
counts in Sym^2(V), V tensor V, S tensor S, Exterior^2(S). Every signed and
unsigned summand is exported; unsigned sums differ as sign controls.
Conservative absolute Weyl sums are below 3.4e15, within i64. Histogram
entries are bounded by the enumerated dimensions, within i32.

All four modes pass with identical payload
416e1e2a2de75d73c63b19479ec5c51118339e6e70398835f04a5433d100c64e.
Normal wall time 0.225625s, replay 0.241954s. Arithmetic runs on the GPU;
host work is compilation, orchestration, hashing and input/output.

## Printed metric diagnostic and next proof obligation

Under the separately stated typed-shorthand interpretation, the printed
candidate is U_h^(1)=(G1-G2)/24. At the rank-nine-Jacobian pure-spinor seed
supported on coordinates 0 and 2, its closure equation passes 726 selected
metric/momentum rows, including 707 nonzero right sides. The shape-image
rank and augmented rank are both two. The predicted coefficients pass
without replacing them by a fitted convention. All four modes agree;
payload 88dfe09a124404f928f952de2e1f3947b650f43e0889d06d7850b4be70102eac.

This is not global polynomial coverage. To compare the constructed Phi_h^(1)
with this candidate globally, construct complete tensor bases, verify global
closure of their difference, and solve/export k Lambda plus an ideal term.
No degree-eight homology makes exactness available once closure is proved;
it does not turn a pointwise closure check into that proof. The expected
ambient solve has 49 rows and 22 gauge plus 17 ideal columns. Quotient
coordinates have 32 rows and 19 gauge columns, with image rank 14.
No irreducibility, off-shell closure, or new nonlinear dynamics is proved.
