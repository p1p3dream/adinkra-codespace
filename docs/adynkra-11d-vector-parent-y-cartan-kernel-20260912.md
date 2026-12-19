# Exact first exterior Cartan kernel

## Result and boundary

The thirteen Y=(10002) highest vectors in V tensor Lambda^16 S are
independent. The map h -> e_0 wedge h has rank8 and kernel dimension5.
This statement is certified in results/vector_parent_y_cartan_wedge_v1.
It is a necessary leading-symbol calculation, not the full first Bianchi
identity, an off-shell prepotential or an irreducibility theorem.

Column order:

1. 00002 copy1
2. 10010 copy1
3. 10002 copy1
4. 20002 copy1
5. 01002 copy1
6. 10002 copy2
7. 10002 copy3
8. 01002 copy2
9. 01002 copy3
10. 01002 copy4
11. 01002 copy5
12. 20002 copy2
13. 20002 copy3

Writing e_i for a coordinate vector in this ordered multiplicity space,
a primitive kernel basis is:

    e_1
    e_2 - e_6
    15 e_2 - 12 e_3 + 988 e_7 + e_9
    2 e_7 - e_11
    247 e_2 - e_13

These combinations use the independently primitive-normalized embedded
highest vectors. They are not Cartesian torsion coefficients.

## Exact arithmetic certificate

All source masks are matched on device in their free-vector blocks.
The ambient matrix A has 1488300 rows and thirteen columns. Since e_0
is the highest spinor and exterior masks use increasing index order,
wedging it kills precisely masks containing bit0. On every remaining
mask the map mask -> mask|1 is injective and has positive wedge sign.
The restricted matrix W therefore has the same kernel as this wedge map.
There are 265828 such rows.

The device constructs exact Gram matrices A^T A and W^T W. Each input
coefficient is bounded by2^22. Tiles contain at most8192 products, so
all tile sums have absolute bound2^57 and fit signed64. Final Gram sums
use signed128. Modular row reduction over three primes gives ranks13
and8, respectively. A nonzero modular minor proves the corresponding
rational rank lower bound, without assuming modular rank is an upper
bound. Five reconstructed primitive rational kernel vectors are checked
against every W row with signed128 accumulation. Their free-coordinate
submatrix is diagonal and nonzero, proving independence. Thus rankW is
at most8 and at least8. No floating-point tolerance is used.

Both sanitizer runs and both ordinary runs agree bit-for-bit. All source,
executable and input hashes were checked before and after execution and
verified again upon local retrieval. Payload SHA256:

    e7457df015d13c48599e4952e2e5224484eb0e1bdf5d9949cf448905a5e44e5b

The negative control tests a deliberately incorrect wedge-bit rule. It
is not represented as a coefficient-mutation test of the entire solver.

## Why this is the relevant Cartan gate

At p=0, use the canonical exterior coproduct

    delta: Lambda^17 S -> S tensor Lambda^16 S.

Equip S with the compact invariant Hermitian form in the stated spinor
basis, and exterior powers with its induced form. The adjoint of delta
is exterior multiplication. Use the same invariant vector-factor form
on both sides; the weight-zero vector has norm squared2, other vector
basis elements have norm squared1. This factor cancels in the adjoint
identity. It need not be inserted into the computational Gram matrix,
which is used only as a positive-definite device for computing rank.

An embedded Y highest vector defines an equivariant embedding i:Y->M16
and the adjoint projection i*. The highest vector of the Cartan product
(10003) in S tensor Y is e_0 tensor y_high. Consequently, the adjoint of
its projected derivative is represented by e_0 wedge i(y_high). Vanishing
on that highest vector is equivalent to vanishing of the equivariant map
on the entire irreducible Cartan factor. Independent embeddings provide
a complete projection basis after taking adjoints, even when the chosen
multiplicity basis is not orthogonal. Coefficient conjugation causes no
change to the reported real rational kernel basis.

This convention identifies the exterior model of the zero-momentum
spinor derivative. A comparison with physical Majorana index placement
and the Cartesian gamma-matrix torsion convention remains a separate
join. No relative normalization for the mixed (11001) condition follows
from the Cartan calculation alone.

## Next gate

Construct the unique non-Cartan (11001) coupling in S tensor Y, apply its
PBW plan to the five surviving Y combinations, and combine with the four
X Cartan images. Determine the relative normalization from the raw
Bianchi tensor convention, not the Dynkin labels. The resulting bounded
necessary-condition kernel is the next deliverable. Parent constraints,
field redefinitions and momentum-dependent completions remain outside
this leading-symbol test.
