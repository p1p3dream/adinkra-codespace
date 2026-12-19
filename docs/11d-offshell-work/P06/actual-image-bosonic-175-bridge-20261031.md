# Joint generic-nonnull bosonic bridge into the actual constrained image

For either sign branch, the old metric and three-form gauge quotients together admit a polynomial, gauge-descending map into the actual rank-120 constrained image. At generic nonnull momentum this map is injective on all **175 bosonic gauge classes**. This is a direct-sum consequence of two separately certified maps, not a supersymmetry-compatible old-field embedding.

Let `J_sigma(h)` be the saved trace-inclusive metric lift. It lies in `C_sigma`, its `Fhat120` image annihilates metric gauge, and its generic-nonnull rank is 55 for both signs. The rank proof separates the transverse symmetric-traceless 54 and scalar 1 and tests a nonzero image on each. Let `S1(A)=-5J1(A)-20J2(A)+14F1(p,A)` be the correctly graded theta16 plus `p`-theta18 three-form lift, with `F1=-K1(p wedge A)`. Its exact source tests put it in both `C_+` and `C_-`; its `Fhat120` image annihilates three-form gauge and is nonzero on the transverse 120 highest vector. Spin(10) irreducibility makes this latter map injective on the full 120-dimensional three-form quotient at nonnull momentum.

At the reference nonnull ray, the old metric quotient is `Sym²(10)=54⊕1` and the old three-form quotient is `Lambda³(10)=120`. The three summands are pairwise inequivalent irreducible Spin(10) representations. Since `Fhat120`, `J_sigma`, and `S1` are Lorentz-equivariant, their nonzero images lie in corresponding distinct isotypic components and cannot cancel. Consequently

```
(h mod metric gauge, A mod three-form gauge)
    |-> Fhat120(J_sigma(h)+S1(A))
```

has kernel zero and rank `54+1+120=175` at the reference ray. Lorentz covariance and homogeneous scaling carry this rank to generic nonnull momentum. Both source lifts have the same combined source grade 16, so the sum is a homogeneous local map; no inverse power of momentum or `p²` is used.

The metric inputs are certified in `actual-image-grade14-vs-metric-grade16-20261031.md` and `actual-image-metric-rank55.json`. The three-form inputs are certified in `actual-image-a3-homogeneous-constrained-bridge-20261031.md`, `a3-q1-theta18-five-column-v1/seal.json`, and `a3-q1-theta18-image-v1/seal.json`. The joint rank uses only representation inequivalence and linearity, not a new 175-column GPU matrix.

This statement does not supply a gravitino map, a chain map of the old supersymmetry laws, physical generic-null `44+84|128` retention, an invariant action, or full-32 off-shell closure. The known metric null-socle parity obstruction remains. The complete old `175|320` quotient is therefore not yet embedded.
