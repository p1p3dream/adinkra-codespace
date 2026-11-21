# Vector contraction and coupled-parent low-type screen

Date: 2026-10-31. This is an exact generic-null screen of a new derivative-dressed vector-parent family, not a universal vector-parent theorem or a GPU result. It does not repeat the completed single-scalar constraints: homogeneous quadratic 3-form/4-form channels kill the nonnull fiber, the scalar quadratic channel retains a large nonnull kernel without furnishing an off-shell gravity construction, homogeneous scalar quartics fail undressed graviton continuation, and the exceptional cubic spinor kernels fail that same undressed continuation. Those conclusions have different scopes and do not apply to this coupled parent.

## Explicit carrier and descent

Let `R=k[p_0,...,p_10]`, `s=p^2`, `U` be the ordinary scalar superfield module, and `V_R` the 11-dimensional vector representation. Let the existing rank-120 source-image operator be `F:U -> I=F(U)`, commuting with all supercharges and Lorentz generators. For any nonzero invariant polynomial `f(s)`, define the local vector contraction

```
L_f: V_R tensor U -> U,       L_f(v)=f(s) p^a v_a,
F_f=F L_f: V_R tensor U -> I.
```

The source supercharges act componentwise on `v_a`; momenta commute with them. Thus `L_f Q_alpha=Q_alpha L_f` and `F_f Q_alpha=Q_alpha F_f`. This gives an explicit new vector-valued source with nonnull generic support and a complete inherited target map. It contains no Euler equations in its relations.

Equivalently take a coupled scalar-plus-vector parent `P=U plus (V_R tensor U)` and impose

```
T'_f(u,v)=u-L_f(v)=0,          C_f=ker T'_f.
```

Here `T'_f Q_alpha=Q_alpha T'_f` exactly, and `C_f` is the graph of `L_f`, hence a free `R`-module isomorphic to `V_R tensor U`. Projection to its scalar slot followed by `F` gives the same `F_f`. This is a genuine coupled source constraint, not a quotient of the current two-constraint image fiber. No gauge quotient is asserted.

The family is complete only among **pure-momentum**, no-extra-tensor, Lorentz-covariant scalar contractions of one vector source: invariant theory gives `Hom_{Spin(11)}(V_R tensor R,R)=k[s] p^a`. It does not include spinor-derivative operators, extra parent representations, independent target intertwiners, or constraints mixing higher source grades.

### The complete engineering-degree-two extension

The same conclusion covers every equivariant vector-to-scalar operator of **engineering degree two**, when `deg D=1`, `deg p=2`, coefficients are polynomial over `k[p_0,...,p_10]`, and no fixed tensors besides the invariant metric, charge form and gamma matrices are admitted. The PBW possibilities are one momentum with no `D`, or two `D` with no explicit momentum. There is no odd-`D` term at this even degree.

The one-momentum channel is `p^a v_a`. For two `D`, use the repository's weighted-bracket convention and frozen flat relation:

```
D_alpha D_beta = D_[alpha D_beta] + (i/2)(C Gamma^a)_(alpha beta) p_a.
```

The antisymmetric PBW symbol lies in `Lambda^2 S = 1 + Lambda^3 V + Lambda^4 V`, with **no vector**. It therefore cannot contract the parent `V` to a scalar. The symmetric square is `Sym^2 S = V + Lambda^2 V + Lambda^5 V`, each once. Only its unique vector projection can contract `V`, and the displayed anticommutator identifies it with `p^a v_a`, up to the fixed nonzero convention scalar. Thus the full degree-two operator space is one-dimensional and has the same intrinsic image and incoming odd-16 block already proved below. This statement uses the full polynomial momentum ring before a mass-shell or null-cone quotient; on a special locus the rank can change without creating a new polynomial operator.

Beyond this bound, the first new channel occurs at engineering degree **14**. It is an **existing abstract polynomial operator**, not merely a character match. The saved exact 935 join identifies the harmonic quartic `H_4=40000` with a multiplicity-one summand of `Lambda^8 S` and fixes the real normalization `iota_935(STF(z^4))=SCALP4S1`. Define, with vector index raised by the pinned metric,

```
B_8(D,p)=Weyl(iota_935(STF(p^4))),
L_14(v)=Weyl(iota_935(STF(v p^3))).
```

Here `STF(v p^3)` is the symmetric harmonic polarization, with **one** external vector input and three momenta. `L_14` is one quarter of the polarization derivative of the *quartic coefficient* of `B_8`, holding the `D` generators fixed. It is not the ordinary derivative of the represented operator, which would also differentiate the momentum-dependent Clifford relation. Super-PBW gives an injective equivariant Weyl map from `Lambda^8 S` to the filtered Clifford algebra. Since the harmonic tensor and `iota_935` are nonzero, `L_14` is a nonzero polynomial operator. Its eight `D` factors make it even, so it commutes exactly with every supercharge by `{Q,D}=0`; Lorentz equivariance follows from the three equivariant maps in its definition. The generic nonnull ordinary scalar source is a faithful regular Clifford module, so `L_14` has nonzero generic support. At the associated-graded level a transverse `v` with `p·v=0` gives a nonzero symbol, proving that `L_14` does not factor through `p·v`. Conversely `L_14(pu)=B_8u`, so the old quartic operator image lies in the vector-parent image. None of these facts proves a different constrained curvature image.

The inventory screen is reproducible, not an informal character glance. `scripts/offshell11/vector_scalar_grade_inventory.py` binds the literal 17-level `LOWER_LEVEL_FIXTURES` table in `src/eleven_dimensional_prepotential.rs` (full-source SHA-256 `d1878d7835c1bf683861a876d9c86adad482808f52cfed6e1c14514a4a400962`, table-body SHA-256 `bc6382c0c32e29fd09a82fb71e66944d606ffe3face85bd9a75b724501f30b33`) and its 33-level validation receipt (SHA-256 `f000732f083d9b85c15e5934b03833cd51caf50a4eadf9ccb10d1c46ca661ba8`). It independently recomputes every `n=0,...,16` exterior-power dimension with the B5 Weyl formula. For each momentum order `q=0,...,7` it derives the complete coefficient channels by the orthogonal harmonic/Pieri rules

```
Sym^q V = sum_(j=0)^floor(q/2) H_(q-2j),
V tensor H_m = H_(m+1) + H_(m-1) + Hook_(m,1)  (m>=1),
V tensor H_0 = V.
```

The script checks the dimension of each resulting `V tensor Sym^q V` against `11 binomial(10+q,q)`, then intersects it with every `Lambda^n S` for all `n+2q<=14`. The receipt contains all **64** tested `(degree,n,q)` rows, including empty intersections and odd-`n` central-parity exclusions: `results/direct_splitting_vector_scalar_grade_20261031/receipt-v2.json`, SHA-256 `b307a7d660ba413e8b8172c70a3cf78ac3d8b75f47e9487c627107c0686671d4`.

| Engineering degree | Nonzero intersections `(n,q; B5 label)` | New channel? |
| --- | --- | --- |
| 2 | `(0,1; 00000)` | no |
| 4 | `(2,1; 00000)` | no |
| 6 | `(0,3; 00000)`, `(4,1; 00000)` | no |
| 8 | `(2,3; 00000)`, `(6,1; 00000)` | no |
| 10 | `(0,5; 00000)`, `(4,3; 00000)`, `(8,1; 00000)` | no |
| 12 | `(2,5; 00000)`, `(6,3; 00000)`, `(10,1; 00000)` | no |
| 14 | four scalar intersections plus `(8,3; 40000)` | **normalized operator exists** |

Every `00000` intersection factors through `p·v` at the associated-graded level. PBW symmetrization is equivariant over characteristic zero, so lower-order completion of those scalar symbols stays in the factor-through-`p·v` family. Odd `n` cannot contribute because its spinorial central parity differs from the tensorial target. The saved join supplies the abstract `40000` Clebsch map and Super-PBW supplies exact supercharge descent; a full coefficient tensor, the constrained source lattice and its generic-null low-type image remain uncomputed. The finite 935 join explicitly did **not** export the global momentum coefficient tensor.

### First exact null gate for the new operator

The proper constrained vector carrier is `C'_L=L_14^{-1}(C_sigma)` with **all** vector inputs allowed, where `C_sigma=ker M_sigma intersect ker N_old`; its image is

```
I'_L=Fhat L_14(C'_L)=Fhat(C_sigma intersect im L_14).
```

It is not `V tensor C_sigma`, and rank of `L_14` alone cannot decide whether `I'_L` differs from `I_sigma=Fhat(C_sigma)`. If `L_14` is onto the ordinary source over the intrinsic generic-null DVR, the two images agree exactly. The first necessary gate therefore tests that surjectivity at a nonzero null ray.

The transported primitive 935 highest seed has 198 signed exterior terms, all with eight `D` labels in the **upper** 16-dimensional active half at `p=+e1`. The normalized `L_14` coefficient for `v=p` is six times this seed. The other ten polarizations have first Cartan weights `3e1` (nine transverse directions) or `2e1` (the opposite null direction). Eight spinor derivative labels with those weights necessarily contain respectively one or two lower-half radical `D` labels. The null Clifford relation has zero radical-radical and radical-active blocks, so every such Weyl operator maps to zero in the semisimple quotient `Cl_32(p)/Jac ≅ Cl_16 ≅ Mat_256`. This is a weight proof for the quotient projections, independently checked against the complete sparse descendants described below.

The executable `scripts/offshell11/vector_grade14_null_semisimple_gate.py` imports the sealed transported seed and normalized join, checks the canonical null gamma bilinear, ports the saved 256-state Fock Weyl-word circuit, and evaluates the one nonzero semisimple block. All odd Fock rows and columns vanish exactly. The even `128×128` block has nonzero determinant modulo `65,521`, `1,000,000,007` and `1,000,000,009`, so its rank over the rationals is exactly 128. The full horizontal `256×2816` map of all eleven projections likewise has rank **128**, not 256. The exact parity zero block gives the upper bound; any modular determinant gives the lower bound. A bit-reversed, untransported seed produces the zero quotient matrix, and coefficient sign and deletion mutations change the exact matrix. An injected odd-block entry is also rejected by the parity check. These are input and structural controls, not an independent export of the ten descendants. See `results/direct_splitting_grade14_null_semisimple_20261031/receipt.json` for source hashes, determinant residues and matrix digest.

The ordinary scalar source is the regular null Clifford module: ordered `D` monomials applied to the top-theta vector have distinct leading contraction monomials, even when the bilinear degenerates. Thus `im L_14` is the right ideal generated by its eleven Clifford coefficients. If its semisimple image had filled `Mat_256`, the nilpotent radical and Nakayama would imply surjectivity over the null fiber and then the DVR. The observed rank defect instead proves only that `L_14` is **not** onto the ordinary source at the null fiber. It does not prove that `Fhat(C_sigma intersect im L_14)` loses the scalar, alters an incoming odd-16 channel, or is a proper subimage of `I_sigma`.

The next decisive test must use the **intrinsic** DVR image, not `Fhat` evaluated only at the null point. In the saved Chevalley source basis, write `p(t)=x0+t x1`; the harmonic coefficient polarization has four powers `t^0` through `t^3`. Its 44 vector-order columns contain only 41 distinct harmonic quartics because three longitudinal columns overlap at adjacent orders. `scripts/offshell11/vector_grade14_null_polarization_export.py` now exports **all** 44 exact normalized sparse `Lambda^8 D` coefficient columns from the sealed 935 path tree. Files named `s1,s2,s3` contain the formal **t** coefficients; the names do not assert `t=p²`. Their maximum path depths are `10,20,30,40`. Source harmonic trace and full source path reconstruction are checked exactly, while an independent formal-label route followed by `Lambda^8(C)` agrees with corrected-D lowering on 160 selected PBW paths. Three overlapping quartic identities agree coefficientwise. The payloads and hashes are bound by `results/direct_splitting_grade14_null_polarizations_20261031/all-orders-receipt.json`; this is a coefficient export, **not** a new GPU calculation or image theorem. The sealed `H_4` trace form has `g(x0,x1)=1`, so `g(p(t),p(t))=2t`. The actual physical `p²` scalar and vector-frame conversion must be bound before feeding these coefficients into a DVR computation.

The needed basis conversion has since been sealed independently by `scripts/offshell11/vector_grade14_chevalley_physical_frame_join.py` and `results/direct_splitting_grade14_frame_join_20261031/receipt.json`. It checks all 11 gamma Clifford generators, all 121 metric pairs, and all 112,640 simple-root commutator entries. In physical order `(z,v1,...,v5,w1,...,w5)`, the Chevalley vectors are `(v1,-w1,-v2,-w2,v3,-w3,-v4,-w4,v5,-w5,-z)`. Hence `g_H4=-2G_physical`, `p(t)=v1-t w1`, and the physical uniformizer is exactly `s=p²=-t`. The integral loader must multiply order-`k` coefficient columns by `(-1)^k` and apply the signed permutation to the external vector components. This frame join is not a Weyl product or source-image result.

What remains is Weyl reduction at `p(s)`, the full radical filtration, the restriction of both actual constraints `M_sigma,N_old`, and the `Fhat` map in the same integral frame. Compute `C'_L`, then the Smith-saturated image lattice `I'_L` and its scalar plus incoming odd-16 Morita blocks. The quartic coefficient and vector-frame bottlenecks are now removed, but a pointwise null contraction still cannot substitute for the intrinsic DVR calculation. No physical-head or irreducibility conclusion follows from rank128 or these exports.

## Exact low-type result at the intrinsic generic-null fiber

Localize at the generic point of the nonzero null cone, with split DVR `O` and uniformizer `s`. The ideal `(p_0,...,p_10)O` is the unit ideal because at least one momentum coordinate is a unit on this patch. Hence `L_1(V_O tensor U_O)=U_O`. Write `f(s)=s^k u(s)` with `u(0) != 0`; `u(s)` is a unit in `O`. The vector-parent image is therefore

```
I_f=F_f(V_O tensor U_O)=f(s) I=s^k I.
```

Multiplication by `f(s)` gives an `O`-linear supercharge- and `Spin(9)`-equivariant isomorphism `I -> I_f`, including their **intrinsic** special fibers:

```
I/sI  ~=  I_f/sI_f.
```

The isomorphism does not identify `I_f/sI_f` with its potentially different pointwise image inside `I/sI`; it keeps the intrinsic lattice quotient. Thus the scalar line still occurs once, both incoming odd-16 channels still occur twice, and their radical-charge coefficients are exactly transported. The established full-image head obstruction gives `Hom(I_f/sI_f,S_physical)=0`. This vector contraction cannot split or remove the offending incoming block, despite retaining nonnull generic support and a physical scalar socle at the generic-null fiber.

This result changes the parent and permits a derivative-dressed scalar projection. It is not the older exclusion of an undressed vector-parent graviton or the zero-momentum `6 -> 17 -> 34` leading complex. It is also not a statement about all vector-valued source maps. At the momentum origin, `(p)` is not the unit ideal and the contraction image differs; no origin conclusion follows.

## Boundary of the other vector equation

The other saved explicit vector equation is `Gamma^a D U_a=0`. Its supercharge descent is immediate from `{D,Q}=0`, but its **undressed** degree-16 graviton highest space was already killed by the rank-two gate in `docs/adynkra-11d-vector-gamma-constraint-graviton-gate-20260913.md`. A derivative-dressed or gauge-subquotient use is outside that gate. However no complete Lorentz- and supercharge-equivariant curvature/extraction map `F_V:ker(Gamma D) -> E` or polynomial gauge map `K_V` is saved for that changed category. Without `F_V`, there is no typed intrinsic image lattice whose scalar and incoming odd-16 block can be computed. Reusing the scalar `F` requires a specified intertwiner `L:ker(Gamma D)->U`; the only complete pure-momentum contraction `L_f` above leaves the block unchanged. An inventory of representation channels or the old leading complex is not the missing operator.

The degree-14 `L_14` above now supplies a concrete higher-order intertwiner into the scalar construction. That does not supply a separate `F_V/K_V` pair for the gamma-trace equation, nor does it certify scalar retention for `I'_L`. The next scalar-parent gate is the integral-frame constrained-image test stated above; the independent gamma-trace construction still needs its own typed curvature and gauge maps.
