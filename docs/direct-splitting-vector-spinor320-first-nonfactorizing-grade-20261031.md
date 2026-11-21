# First nonfactorizing 320-valued parent gate

The gamma-traceless vector-spinor `(10001)`, dimension 320, is the Gates-motivated alternative to another form-valued parent. Let `P_320=ker(Gamma^a Psi_a)` inside `V tensor S`, and take a strict source `P_320 tensor C_sigma` with every scalar-`K` coefficient in the saved two-constraint source. The target is initially scalar `U`, followed by the saved `Fhat`. This is a proposed *different carrier*, not a claim that it has a physical quotient.

The [exact first-grade receipt](../results/direct_splitting_vector_spinor320_first_grade_20261031/receipt.json) binds the 11D gamma payload and the saved B5 exterior inventory. It checks the following finite grades:

| Engineering grade | Exterior symbol | Channels to scalar | Result |
| --- | --- | ---: | --- |
| 1 | `D` | 0 | `320` is absent from `S` |
| 3 | `p D` | 1 | factors through `p dot Psi` |
| 3 | `D^3` | 0 | `Lambda^3 S=00001+01001+00101` has no `10001` |
| 5 | `p^2 D` | 1 | factors through `p dot Psi` and `slash(p)` |
| 5 | `D^5` | 0 | `Lambda^5 S` has no `10001` |
| 5 | `p D^3` | 2 | one factorizing `00001`, one new `01001` |

Here `p^2 D` denotes two symmetric vector momenta, not only the trace invariant `sD`. The `65 tensor S` minuscule-spinor rule gives one `320` channel; the trace `S` supplies none. At `pD^3`, the exact saved decompositions are

```text
Lambda^3 S = 00001 + 01001 + 00101,
V tensor 320 = 00001 + 01001 + 10001 + 20001.
```

Their intersection has exactly two multiplicity-one channels. The `00001` channel factors through `p dot Psi`, since `Hom(S,Lambda^3 S)` is one-dimensional. The `01001` channel cannot factor through that spinor contraction because it lies in a different irreducible intermediate representation.

The lower-grade factorization is not merely formal. Along the split curve `p(s)=v1+s w1`, the exact gamma frame has `v1²=w1²=0`, `{v1,w1}=1`, and a unit transverse gamma `H²=1`. For every spinor `z`, the `O`-integral section

```text
Psi_w1 = 2z,
Psi_H  = -2 Gamma_H Gamma_w1 z,
Psi_v1 = 0
```

has zero gamma trace and satisfies `p(s) dot Psi=z` for all `s`. The receipt checks the full 32-by-32 identities and a sign mutation. Thus `p dot:P_320→S` is surjective over `O`, even after tensoring with `C_sigma`. Every operator that factors through this contraction has exactly the already-tested strict spinor-parent image and inherits its no-physical-head theorem. A separate GPU calculation of those channels would be redundant.

The first genuinely new bounded calculation is therefore **only** the `01001` channel of `pD^3`. The [exact cubic-symbol receipt](../results/direct_splitting_vector_spinor320_cubic_symbol_20261031/receipt.json), SHA-256 `740913454277c808ff968181c4e3ecf126ef751b2b5b3ac7b23122b42f74bc3b`, now supplies an explicit gamma-Clebsch tensor:

```text
T_(a delta; b,ijk)
  = antisym_(ijk) sum_c (C Gamma_(a b c))_(ij) (C Gamma^c)_(k delta).
```

The parent is gamma-traceless in `(a,delta)` and `p_b` contracts the momentum slot. The receipt checks the complete 11D Clifford frame, symmetry of all `C Gamma^c`, skewness of all `C Gamma_(abc)`, and 9,912,320 exact Lie entries for their full 55-generator covariance. At `p=e0`, set `Psi_0=0`, `Psi_1=z`, `Psi_2=-Gamma_2 Gamma_1 z` with `z` the first spinor basis vector. Then `Gamma^a Psi_a=0` and `p dot Psi=0`, yet the cubic exterior symbol has 40 nonzero triples, maximal coefficient magnitude 4, and coordinate `(0,7,23)=2`. An independent six-permutation antisymmetrization agrees. This proves nonfactorization through `p dot Psi`; because the two-channel inventory is complete, the surviving component is `01001`. A sign mutation breaks gamma-tracelessness. Super-PBW symmetrization lifts the nonzero exterior symbol to a polynomial odd `D` operator, and `{Q,D}=0` supplies graded descent. The full null-curve operator, scalar retention, intrinsic odd-16 Smith lattice, and gauge law are still uncomputed.

Next exact pass/fail gate: normalize this explicit tensor as an `O`-integral `p(s)D^3` PBW operator and evaluate it on only the complete low scalar-`K` types `1,9,16` over the split DVR. First require a unit primitive scalar in the `Fhat` image. If absent, stop. If present, compute the two-dimensional high odd-16 transfer and the intrinsic incoming radical coefficient. Do not launch a large GPU job before the full source-component constraints and PBW action contract are sealed.
