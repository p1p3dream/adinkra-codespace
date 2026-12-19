# Strict four-form 330 parent: low-type probes and first-momentum constraints

Status: the scalar overlap has an independent replay. The high-16 rank is a leading probe, not yet an intrinsic `Fhat` lattice-transfer theorem. The first-momentum constraint transfers await independent audit. **No physical-head conclusion is promoted for this carrier.** The calculations are scoped to the split generic-null DVR and the two saved source branches.

## First-grade parent and retained scalar

The first nonzero even scalar map from a four-form-valued parent is the unique 330 channel in `Lambda^2 S=1+165+330`, using two spinor derivatives:

```text
L330(C,u) = (C Gamma_abcd)_{ij} W(D_i wedge D_j) C^{abcd} u.
```

The source is initially `Lambda^4 V tensor C_sigma`, with `C_sigma=ker M_sigma intersect ker N_old`. The four-form restricts to `Spin(9)` as `126+84+84+36`. At the null frame, the 36 polarizations `v1 wedge w1 wedge H_i wedge H_j` have purely one-radical bilinears, rank 36 at two primes. The complete scalar-source `K_{36,N2}` has exactly two channels: physical44 times radical36 and physical84 times radical84. Both saved constraints vanish on the entire `K36` lattice: the `M_sigma` image has no 36, and the `N_old` image has none because 672 occurs zero times in `128 tensor 36`.

Two explicit invariant contractions of those channels were evaluated on four independent physical scalar coordinates with the pinned charge-dual bridge. Relative to the primitive old scalar `b`, the raw ratios are `-41472` and `+41472`. Dividing by the independently pinned inverse-Morita factor `192^2` gives **units `-9/8` and `+9/8`**. Their sum cancels, so the two-dimensional source span, not either basis vector alone, is the relevant input. A one-polarization sign mutation destroys four-coordinate proportionality. The [scalar receipt](../results/direct_splitting_fourform330_scalar_20261031/receipt.json) has SHA-256 `b6fba71495d3a1347d671a3142f10b66b645fb7f1ae4ab32076d5a7961370239`; its [independent audit](../results/direct_splitting_fourform330_scalar_20261031/independent_audit.json) has SHA-256 `b825a040d424a527d19f13ecd8c0f27eb5c6cab1749ab604fff8118d12d4063e`.

## Incoming high-16 block

The other null-leg `84` polarizations are `v1 wedge H_i wedge H_j wedge H_k`. Their bilinears are purely active bivectors. The two saved integral scalar-source type-16 `N2` maps `y4,y2` belong componentwise to both `C_sigma` branches. Coupling each with the unique triple-gamma `84 tensor 16 ->16` map gives two complete Spin(9) intertwiners. All 36 generator-pair source and operator covariance checks pass, and the source Lie-sign mutation is detected.

After the saved high-envelope projection, their exact two-by-two minor at rows `(1,110),(1,158)` is

```text
-1634991299832044904210401364273423974400000000.
```

This is a nonzero leading rank-two witness in the projected block. The opposite-null term in `p(s)=v1+s w1` has only the complementary radical-radical block, so it does not change this leading `N2` minor. The current [high receipt](../results/direct_splitting_fourform330_high_20261031/receipt.json) has SHA-256 `1afee41a5e10f22499693c7deaa7ee163102dee1dd5aec056f2f5c671bc062d2`. The [independent high audit](../results/direct_splitting_fourform330_high_20261031/independent_audit.json), SHA-256 `2249a116cfa2581f9c50578619fda19f75ced7a65a4deeae29b16a7b6241b9bb`, reproduces the full source/operator Lie covariance, opposite-null block, charge-dual support and exact minor. It does not supply intrinsic Fhat lattice transfer.

The remaining decisive gate is to identify the projected rank-two output with **two independent generators of the intrinsic `Fhat` odd-16 image lattice**, including normalization and possible overlap with lower-envelope terms. Only then can Nakayama transfer the old incoming radical obstruction. The scalar overlap alone does not settle this. The present evidence does not yet prove absence or existence of a physical quotient.

## Complete first-momentum constraints on the external four-form

For a constraint linear in `p` and acting only on the external four-form index, the complete Lorentz target inventory is

```text
V tensor Lambda^4 V = Lambda^3 V (165) + Lambda^5 V (462) + hook (3003).
```

Each channel occurs once. Extra target copies or nonzero polynomial scalar multipliers do not change its generic kernel. The three maps are contraction `i_p C`, wedge `p wedge C`, and the Cartan hook projection.

* `p wedge C=0` has rank 210 and a 120-dimensional generic kernel. It retains the same audited scalar 36 witness and both projected high-16 `p wedge H^3` source witnesses. A physical-head conclusion still requires the intrinsic `Fhat` transfer gate above.
* `i_p C=0` has rank 120 and a 210-dimensional generic kernel. The displayed scalar 36 is not in this kernel at the null point. Nevertheless, every probed high-16 polarization has the **exact integral lift** `(v1-s w1) wedge H^3` for `p(s)=v1+s w1`, since `i_{p(s)}((v1-s w1) wedge H^3)=0`. Its leading projected minor is unchanged. If the two lifted lines are later shown to generate the old intrinsic odd-16 lattice, Q-stability and the old unit incoming map would force the primitive old scalar into this image too. That implication is conditional, not an established quotient obstruction.
* The hook map is generically injective. At nonnull `p=e0`, the source decomposes under `Spin(10)` as irreducible `120+210`. The hook projection is nonzero on each: its `H_{0|0123}` value is `7/8` on `e0 wedge e1 wedge e2 wedge e3`, and its `H_{0|1234}` value is `4/5` on the transverse four-form. Equivariance and inequivalence make the whole fixed-p map injective. Thus imposing this full superfield constraint leaves zero generic polynomial source.

Any nonempty combination containing the hook channel is likewise generically zero. Imposing both `p wedge C=0` and `i_p C=0` also gives `p^2 C=0` by the Cartan identity; over the unrestricted polynomial momentum ring the source is torsionfree, so `C=0`. The [exact form screen](../results/direct_splitting_fourform330_p_linear_20261031/receipt.json), SHA-256 `65df2ff05394a22999ad150f557c195b9b296f4e05ae1267fbe6e0596d085caa`, checks the wedge, contraction and joint ranks at null and nonnull points over two primes, 3×36 scalar and 3×84 high lifts, and a wrong-lift mutation. Its [independent arithmetic audit](../results/direct_splitting_fourform330_p_linear_20261031/independent_audit.json), SHA-256 `987643904ca998c64c53267ef5e134334e1c00331e9856face4b808a7f4038a1`, confirms this scope and does not claim intrinsic transfer.

These are the complete **form-only, momentum-linear** constraints, not a classification of constraints mixing external form and scalar-source `D` components, of higher momentum degree, or of gauge-subquotient graphs. Direct sums of **already proved** no-head strict parents cannot lower the incoming rank. The 330 parent is not yet in that proved set. A genuinely new escape would correlate source components across channels so that the intrinsic high-16 image rank drops while a primitive scalar survives. No such Q-stable correlated graph is supplied here.

The first derivative-correlated alternative is screened separately in [the Γ4D leading note](direct-splitting-fourform330-gamma4d-leading-screen-20261031.md). That note is not a complete constrained-kernel calculation.
