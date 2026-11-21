# Strict grade-14 vector source: exact transverse low-type kernel

Date: 2026-10-31. Scope: the characteristic-zero split generic-null DVR and the specified strict grade-14 vector-parent carrier. The leading transverse calculation is supplemented by an exact incoming-radical gate. This is not a global irreducibility or off-shell theorem.

## Distinct carrier and scalar retention

The earlier grade-14 vector carrier used the preimage source `L^-1(C_sigma)`. The stricter construction instead uses

```
C''_L=V tensor C_sigma,
I''_L=Fhat L(C''_L),
```

where `C_sigma=ker M_sigma intersect ker N_old` and `L(v,p)=Weyl(iota_935(STF(v p^3)))`. This is a genuine smaller polynomial source, not another name for the preimage. It remains Lorentz- and supercharge-stable because `C_sigma` is stable and `L` is an even `D`-left intertwiner.

The nine vector components `X_i` of the previously certified scalar witness belong to the complete reduced source type `9`. Both old constraints vanish identically over the DVR on the entire type `9`, so each `X_i` belongs to `C_sigma`. Therefore the same `O`-integral vector input belongs to `C''_L` and maps to `Y(0)=(99/8)b`, preserving a unit multiple of the old primitive scalar image line in **both** strict-source branches.

## Complete finite transverse N1 source block

The radical-degree-one Clifford-operator subspace is `Lambda^1(16) subset End(S_rad)`. The transverse vector is `9`, and the first physical factor is `44+84|128`. Exact B4 Weyl-alternating characters give

```
mult_16(9 tensor 44 tensor 16)=1,
mult_16(9 tensor 84 tensor 16)=2.
```

The physical `128` factor cannot contribute to target `16` by central parity. Thus this fixed source block has **exactly three** intertwiner channels. The [character receipt](../results/direct_splitting_grade14_strict_source_character_20261031/receipt.json) derives these and the target multiplicity bounds from explicit 384-term B4 Weyl sums, not a guessed Clebsch count.

Two `84` channels are the fully checked `Hrad Gamma_[lijk]` and `delta_l[i Hrad Gamma_jk]` maps, called `X4` and `X2`. The third `44` channel is

```
X44[l,ij,a;alpha]
  =9[delta_li(Hrad Gamma_j)[a,alpha]
     +delta_lj(Hrad Gamma_i)[a,alpha]
     -(2/9)delta_ij(Hrad Gamma_l)[a,alpha]].
```

It is symmetric and traceless. The [44-channel receipt](../results/direct_splitting_grade14_strict_source_44_20261031/receipt.json) binds its physical basis to the saved `NULLQH01` embedding: eight diagonal differences followed by 36 off-diagonal pairs. It has 152 sparse terms at source spinor `alpha=0`; all 44×45 basis comparisons and all 36×16 exact Lie covariance identities pass. The two `84` channels passed 435,456 exact Lie-coordinate checks separately. The derivative-label dual action is transported to the Fock labels by the exact charge-dual `T` before operator evaluation.

## Exact constraint rows

On the odd radical-degree source block, the `N_old` target consists of the **odd-parity pairing** of its two `q=+/-3` 672 modules. The character receipt gives

```
mult_16(9 tensor 672 tensor S_rad*)=1
```

for this paired target. The only nonzero tensor-product contribution is `672 in 128 tensor 84`, with multiplicity one; `128 tensor44` and `16 tensor44/84` give zero. Therefore `N_old` restricted to the three source intertwiners is **one row**. Its coefficient ratio is fixed by one separating target coordinate once a nonzero value is shown.

At the reference `p²=1`, quartic polarization gives `L(p,p)=L_v1+L_w1`. The exact old normalization is `B8_old=(65/8)L(p,p)`, equivalently `B8_old=B8_Weyl_integer_numerator/16` in the exported binary convention. This normalization is independently checked by the [exact N-row receipt](../results/direct_splitting_grade14_strict_source_n_row_20261031/receipt.json): a mixed `q²=9` Fock vector has nonzero projections onto both B8 eigenbranches, and the integer operator satisfies `(B8_num-15360)(B8_num+84480)=0` on that vector. These are precisely `(8/65)` times the saved old eigenvalues `960` and `-5280`, after multiplying the exported `L` coefficients by 130. Since the scalar 935 intertwiner is unique and both normalizations are nonzero, this fixes their global proportionality; it is not a fit to the three source residuals.

The same receipt applies the exact integer polynomial `product_(m=0..8,m!=3)((2q)^2-4m²)` to the three source maps at source spinor `alpha=0`, transverse vector component 0 and dual Fock column 63. At first-two-Fock coordinate `(3,188)`, the `B8_num-15360` residuals are

```
X4:  -75219892558626816000,
X2:  -75219892558626816000,
X44: 0.
```

The first value is nonzero. Because the three outputs are equivariant maps into a multiplicity-one target, this single separating coordinate gives the **full** row, up to a common nonzero scalar:

```
N_old | span(X4,X2,X44)  ~  [1, 1, 0].
```

The earlier [72-slice modular screen](../results/direct_splitting_grade14_strict_source_b8_20261031/receipt.json) is a control, not the zero proof: it finds 18 nonzero N residual slices, all at the third-factor 84 column 63. Its other modular zeros are not promoted to characteristic-zero identities.

The `M_sigma` image is one first-two-factor singlet, and `mult_16(9 tensor S_rad*)=1`, so it supplies at most one row. Its support is the extreme `q²=64` two-line block. The [exact q8-row receipt](../results/direct_splitting_grade14_strict_source_m_row_20261031/receipt.json) checks all 128 coordinates at the chosen source spinor/vector/dual-column slice and gives

```
P8 X2=P8 X4,        7 P8 X44=-33 P8 X4.
```

The N1 source is odd in radical degree, and `q²` preserves that parity. One sign branch of `M_sigma` annihilates this odd q8 line; the other has row proportional to `[1,1,-33/7]`. The exact sign label `+` versus `-` is **not assigned here**, because the saved q± extreme basis phase has not yet been joined to the null `(-1)^N` convention.

Both constraints are homogeneous under the same radical-degree scaling used for `Fhat`. Hence their zero kernels on constant N1 source intertwiners at `p²=1` extend as polynomial identities along the split DVR; the reference-fiber row is not substituted for an arbitrary null evaluation.

## Exact projected L transfer and bounded conclusion

At `s=0`, transverse `L` has one radical generator and maps these N1 sources to N2. The high-envelope projector `P6` onto `q²=36` and even radical parity is two-dimensional in target type `16`. The [exact high-row receipt](../results/direct_splitting_grade14_strict_source_high_row_20261031/receipt.json) applies the integer `2q` projector to complete first-two-Fock-factor outputs. It checks all 64 coordinates and finds

```
5 P6 L(0)X44=63 P6 L(0)X4,
det(P6 L(0)X4, P6 L(0)X2) !=0.
```

The displayed exact Gaussian determinant at the two pinned coordinates is `324403035680961290517936778625679360000000` before common projector/operator denominators. Thus the transfer row is `[X4,X2,(63/5)X4]` in the `X4,X2` target basis.

For the branch where `M_sigma` annihilates the odd q8 line, the transverse N1 kernel is `a+b=0`, spanned by `X4-X2` and `X44`. Their high images are independent. They already span the full two-dimensional high N2 target, so the same N2-generation and Nakayama argument as in the preimage-carrier theorem proves equality of the **complete even-N odd-16 image lattice** for this strict branch. Combined with the retained scalar line and old nonzero incoming radical map, this branch has **no physical quotient** over the split generic-null DVR.

For the branch where `M_sigma` is active, the transverse N1 kernel is `a+b=0`, `c=0`, hence only `X4-X2`. Its high transfer has rank one. The remaining leading-fiber source channels can now be bounded without guessing from the two radical Fock factors separately. The pinned operator-coordinate contract defines `N` as exterior/PBW degree on `End(S_rad)`, and its degree-zero line is the identity. The [N0 contraction receipt](../results/direct_splitting_grade14_radical_n0_20261031/receipt.json) checks `N(I)=0` at all 256 radical Fock columns with 4,096 exact gamma contributions. Thus `K_N0=S_D tensor 1=44+84|128`, so **`K_{16,N0}=0`**. The earlier assertion that this multiplicity was nonzero conflated one radical Fock factor with the diagonal identity in `End(S_rad)`.

At `s=0`, the physical `v1` operator has radical PBW degree zero, all nine transverse operators degree one, and the physical `w1` operator degree two. These are exhaustive vector polarizations. Therefore only `v1 tensor K_{16,N2}`, transverse `9 tensor K_{16,N1}`, and `w1 tensor K_{16,N0}` can reach the high N2 block. The last is absent. The [longitudinal receipt](../results/direct_splitting_grade14_strict_longitudinal_v1_20261031/receipt.json) binds the 411-term `L_v1(0)` operator to the sealed exterior series and charge-dual frame, checks all 128 physical-128 basis columns lie in the odd active Fock half, then verifies exact annihilation of **all 128 odd active Fock states**. It also checks nonzero action on all 128 even states and detects a one-coefficient mutation. A type-16 N2 source has even radical degree and must therefore sit in physical 128 by Spin(9) central parity. Consequently the **entire** `v1 tensor K_{16,N2}` contribution has zero leading transfer, not merely the two sampled source maps. The sample high outputs are exactly zero before projection.

It follows that the complete `s=0` high-envelope transfer of the active branch from `O`-integral strict-source inputs has rank **one**, generated by the transverse `X4-X2` line. This is a full **leading-fiber** statement, not by itself a saturated DVR image theorem.

## First positive-valuation screen

The [exact character and PBW inventory](../results/direct_splitting_grade14_strict_first_valuation_20261031/receipt.json) finds eleven new potential source intertwiners at valuation one: two `w1 tensor K_{16,N2}` and nine transverse `9 tensor K_{16,N3}` (three through physical `44`, six through physical `84`). The `v1 tensor K_{16,N2}` route first becomes possible at valuation two after the full odd-half zero above. These are source-channel counts and necessary valuation bounds, not transfer ranks.

The two previously constructed `y4,y2` maps have independent high projections and therefore span the two-dimensional **high-envelope N2 slice**. No claim that they span the full `K_{16,N2}` is needed here. Unlike the transverse `X` maps, these are type `16` inside the **scalar source `K` itself**. The pinned physical-socle source theorem proves `M_sigma` and `N_old` vanish on the full scalar-source type `16` over `O`, so both `w1 tensor y4,y2` inputs satisfy both constraints in either sign branch. There is no contradiction with the nonzero transverse N row: `X4,X2,X44` are type `16` only in `V9 tensor K`, whose `K` components need not lie in scalar-source type `16`.

The [exact `w1` first-order receipt](../results/direct_splitting_grade14_strict_w1_n2_s1_20261031/receipt.json) expands the charge-dual transported Weyl series, reconstructs each `y` as an exterior-degree-two symbol, checks its complete Fock replay, and independently tests the radical `W2 W2` product on 77 Fock cases with a mutation control. The `w1` operator has 11,168 order-zero radical-degree-two PBW terms and 213 order-one radical-degree-zero terms. The direct order-one N2 output is **not** the image coefficient by itself: the order-zero N4 output contributes at order one after the bound `Fhat` scaling. Summing both gives two independent high rows, with exact determinant `-286576603630847024967415692840233544450048000000000` at the pinned Fock coordinates. The determinant between the leading `X4-X2` row and either first-order `w1` row is nonzero, with magnitude `5566756092285295745287795121216657817600000000`.

Together with the exhaustive rank-one leading bound, these data yield candidate normalized high-envelope Smith valuations `[0,1]` for the active strict branch. This conclusion depends on the saved `Fhat` N4-to-N2 scaling normalization and needs independent replay before it is used as an intrinsic image statement. It does **not** determine the incoming radical map, a physical quotient, a splitting, or off-shell closure.

## Incoming radical gate and scoped head theorem

The leading odd-`16` source is `z=y4-y2`, obtained from the constraint-allowed transverse input `X4-X2`. Its physical first factor is `128` and its radical PBW degree is two, so it is odd. The pinned right-charge convention is `Q_d(x)=-alpha(x)d`. For radical-first PBW monomials `x=r_I t_J`, moving the right charge past the active word gives `Q_d(x)=-(-1)^|I| r_I r_a t_J`. Thus at radical degree two the actual null right-Q top action is **minus** the raw right exterior wedge, taking degree two to three. The original D charge index is contragredient to the source-spinor index, so the invariant contraction is `delta_(old D,alpha)`. After the signed charge-dual bridge `T`, the corresponding radical charge is `T(alpha)`. Applying the internal spinor-lowering `H` again at this point is a **different, incorrect contraction**: that trial failed scalar proportionality across the four target coordinates.

The [exact incoming coordinate receipt](../results/direct_splitting_grade14_strict_incoming_radical_20261031/receipt.json) builds all 16 source-spinor columns of `z`, performs the raw right-radical exterior wedge and invariant contraction, then evaluates four mixed-variance physical coordinates of the resulting 704-term N3 symbol. The raw-wedge numerator values are `[-5693276160,+5693276160,+5693276160,-5693276160]`; the saved scalar preimage `b` has coordinates `[48,-48,-48,48]`. All four ratios are equal after the common `130*192²` denominator. Applying the actual-Q minus sign gives

```
contracted Q_rad(z) = (+99/4) b   in the scalar N3 line.
```

The saved scalar14 N matrix has one-dimensional N3 eigenspace: modular rank 13 at two primes gives a characteristic-zero rank **lower bound** 13 and hence kernel-dimension upper bound one; the explicit nonzero vector `b` supplies the matching lower bound. The receipt independently checks the saved `v3(b)=16`, so `Fhat(b)` is not annihilated, and detects a sign mutation in one source-spinor summand. Its wrong double-`H` convention control fails scalar proportionality across the same four coordinates. The retained scalar source has leading coefficient `(99/8)b`, so the exact incoming coefficient in that normalization is `(+99/4)/(99/8)=+2`. The [independent incoming audit](direct-splitting-grade14-strict-incoming-independent-audit-20261031.md), SHA-256 `691cf7cd68f637d272d58b2dd90bb4e43dd6afb6530fe69df2f8cd7f06b77a29`, separately checks the source/right-charge convention, scalar14 line, `Fhat` N2 overlap, and intrinsic primitivity.

The intrinsic-lattice step is not a pointwise shortcut. Write `z_src=y4-y2` for the scalar-source preimage and `Z=Fhat(z_src)` for its strict **image** element. Let `I_old,16` be the saved old odd-`16` image lattice and `I_strict,16` the sublattice generated by strict vector inputs. The exact high projection of `Z` is nonzero modulo `s I_old,16`. If `Z` lay in `s I_strict,16`, its inclusion into `I_old,16` would put it in `s I_old,16`, a contradiction. Thus `Z` is primitive in the **strict intrinsic** odd-`16` fiber. Likewise the retained scalar source maps to a unit multiple of the old scalar generator `m(s)`, so the strict scalar lattice equals `O m(s)`. The N3 result above and `Fhat` commuting with right `Q` give the scalar projection of `Q(Z)` as `(+99/4+O(s))m(s)`; higher scalar source grades enter at strictly higher `s` valuation by the saved scalar14 scaling formula. Relative to the strict scalar generator `(99/8+O(s))m(s)`, the reduced coefficient is `+2`.

Any active-Clifford and Spin(9)-equivariant map from the strict intrinsic fiber to the physical `S=(44+84|128)` must be nonzero on its unique scalar Morita line. The primitive odd-`16` class `Z` has a radical-charge image with coefficient `+2` on that line. Therefore such a map cannot kill the radical ideal, and no null-supertranslation/Spin(9)-equivariant physical quotient exists. The `M_sigma`-annihilating branch was already excluded by equality of its complete odd-`16` image lattice with the old no-head lattice. The incoming calculation excludes the other, `M_sigma`-active branch. Together they give

```
Hom_(null-SUSY,Spin9)(I''_L/s I''_L, S)=0
```

for **both** sign branches of the specified strict carrier `I''_L=Fhat L(V tensor C_sigma)` over this split generic-null DVR. The unresolved identification of which branch is called `+` or `-` does not affect the two-branch conclusion. This is not a theorem about arbitrary parents, global polynomial sheaves, irreducibility of the whole scalar superfield, an invariant complement in another carrier, off-shell auxiliary fields, or Einstein equations. A different constrained/gauge subquotient can still change the head.

## Next finite gate

Resolve the phase of `M_sigma` on the odd q8 line for branch naming, and test a genuinely different constraint or gauge subquotient if a physical quotient is sought. The nine transverse N3 channels may affect the order-one odd-`16` generator but cannot erase the exhibited nonzero incoming coefficient on the primitive leading line. A rank defect or Smith valuation alone would not have proved this no-quotient theorem; the explicit right-charge calculation is decisive.
