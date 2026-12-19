# Exact timelike mixed-residual image multiplicities

September 13, 2026. A necessary-condition auxiliary construction result.

For the frozen793-dimensional seed, the Spin(10) multiplicities in spatial
exterior degrees(0,1,2,3,4) are:

| Image |1 |10 |45 |120 |210 | Total dimension |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
|R_XB |1 |4 |4 |3 |1 |791 |
|R_XX |3 |4 |4 |3 |1 |793 |
|Union |3 |4 |4 |3 |1 |793 |

Thus every nonscalar seed direction is already reached by the old-boson
mixed residual. The auxiliary self-residual reaches the entire seed.
These are images after ranging over all charge pairs and all source
coordinates, not ranks of one fixed charge pair.

For XB the scalar coordinates are, in order, the degree-zero scalar,
the time component of the first vector copy, and the time component of
the second vector copy. The image is the line(0,1,7). The exact Gram
kernel has basis(1,0,0) and(0,-7,1). This statement is in the frozen seed
normalization; it is not a new Lorentz-invariant scalar submultiplet.

## Why these are complete image dimensions

The companion image-gate document fixes the positive invariant charge
and source metrics. All46080 compact spinor-generator matrix entries
satisfy skew-transpose, joining the charge metric to the actual basis.
XB includes the inverse metric for symmetric-tensor source coordinates,
with weight1 on off-diagonal entries and2 on diagonal entries. Ordered
charge pairs are contracted with the full tensor-product metric.

Covariance of the already certified gamma/Euler/component maps gives
Spin(10)-equivariance after fixing timelike momentum and its stable
canonical gauge. The positive image Grams commute with Spin(10). The
five inequivalent irreducible exterior-form types therefore reduce the
complete image calculation to their multiplicity spaces, including all
copy mixing. This is the reason representative-coordinate calculations
suffice, not an extrapolation from a sampled rank.

The device computes every mixing coefficient on two independently
chosen spatial coordinate forms and obtains identical matrices. It
performs101105664 direct int64 Gram-product terms, with checked input
bounds. Exact rational elimination, with gcd cancellation and overflow
checks, gives both ranks and explicit kernels. Original normalized Gram
matrices annihilate all exported kernel vectors. The positive Gram sum
certifies the union image independently.

## What this forces next

For any extension of this fixed seed, the equation

R_XX,ab+n_a t_b+n_b t_a=0

requires the combined images of the maps n_a from new fermions into X
to span all793 seed directions. Dropping an untouched part of X cannot
solve the equation: no such part remains for this residual family.
This is a necessary image condition, not a sufficient common factorization.

The independently nonzero BX residual also requires a local new-fermion
map into the old boson variations. With the usual engineering weights
h,A at0, psi at1/2, and X at1, fermions introduced only at weight3/2 cannot
supply that map without negative derivative order. A tower restricted to
adding only that higher-weight fermion layer therefore cannot repair the
frozen seed. Extra fermions of an allowed lower weight, or an explicitly
changed ansatz, are needed. This does not identify their complete Lorentz
content or solve their own closure equations.

No scalar-U embedding, auxiliary elimination, off-shell closure or
irreducibility theorem follows from these image calculations. The seed
factorization is fixed; changing its Fierz presentation or old laws is a
new bounded experiment, not silently included in this result.

## Receipts

All four modes pass with identical report and payload:
normal0.395s, memcheck2.478s, synccheck1.976s, replay0.391s.
All v1 coefficient-residual checks and40960 independent sampled int64
product checks are repeated and pass. No modular or floating tolerance
rank test is used for the image multiplicities.

Both-host seal:
`results/constrained_construction_mixed_residual_v2/sealed_report.json`
SHA256`3b62cabab7714b44d06b28b224e70b3369555f657575c7a1cae357a6223151be`.
All24 input/artifact bindings were verified locally after retrieval.
