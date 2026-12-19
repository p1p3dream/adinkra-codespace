# A literal nonzero five-radical metric row and its cubic-compatible lift

**Result.** The actual metric class \(w=[x]\), \(x=\Phi(\ell^2)\), has a five-radical descendant that is not genuine gauge. One \(\theta^6\) coefficient of its Euler source in the active-only pure-spinor slice is nonzero. The matching six-letter annihilator equation is therefore inhomogeneous. It can nevertheless be satisfied on the **same** column as the exact cubic null-rotation kernel equation. A single algebraic completion satisfies the entire sixth radical ideal power for this one rotation. No lower-word annihilator or simultaneous first-r Lorentz-equivariance conclusion follows.

## Genuine gauge at count zero

Use the [same minimal gravitational polynomial comparison](p05_full32_pure_spinor_full_first_normal_transport-20261203.md) with the ordinary-resolution premise. The transverse three-form class has radical count three: each momentum-degree \(m\) term is \(\lambda^3\theta^{3+2m}\), and the null-frame boost compares weight \(6+2m-2c\) with \(2m\). The active Clifford action preserves this count and generates the entire ordinary simple of 256 states from a nonzero transverse class. Hence \(H^3(A_k)\) is concentrated at count three, and in particular vanishes at count zero. This uses the full ordinary spectrum, not a claim about all cochain dimensions.

The raw metric comparison \(x=\Phi(\ell^2)\) has count five by the [literal boost rule](p05_full32_nonminimal_metric_annihilator_slice-20261203.md). Every five-letter radical word \(R_J\) therefore gives \(R_Jx\) of count zero. It is genuine gauge if and only if its Euler vanishes. For the nonzero test use the actual chain map and the odd signs:
\[
 d_k R_J x=-R_J d_k x=-R_J\Phi\!\left(E_{\rm met}(k)\ell^2\right).
\]
This avoids solving a gauge primitive for a nongauge coefficient or expanding \(x\).

## One exact theta-six Euler component

Use the archived real Majorana symbol frame of the component matrices, complexified for the coefficient test. Take \(k=(e_0-e_1)/2\) in the ordinary momentum convention and the metric column \((e_0+e_1)^2\) in the covector components. The normalized opposite null vector differs by a nonzero scalar. A constant complex spin-frame change takes the normalized pair to the pinned pair; covariant transport takes the entire five-radical coefficient tensor with it. Nonzero in this frame is therefore nonzero for the pinned five-word tensor, without claiming that the same numerical coordinate labels in two frames agree.

The literal \(\Gamma_0-\Gamma_1\) annihilates exactly labels 0 through 15. Use
\[
 \lambda=e_{16}+i e_{18},\qquad
 \theta^1\theta^2\theta^4\theta^7\theta^{14}\theta^{31}.
\]
The checker verifies all eleven pure-spinor quadrics by the archived matrices; the bivector with labels \((0,10)\) is \(-2\), so this is not the exceptional Cartan slice. The ordinary metric Euler array on the chosen input is the transverse diagonal: in the raw bosonic array scale, entries 4 for \(i=i=2,\ldots,10\) and zero elsewhere. The actual kinetic scale is fixed by the coefficient join and is common and nonzero on this metric block.

The ghost-four metric antifield has internal degree 10 and degree \(\theta^6\) at momentum degree zero. Terms with positive momentum degree have \(\theta^{6+2m}\), so none contributes to the chosen degree-six coefficient. At degree six [the finite comparison circuit](../../adynkra-11d-finite-koszul-comparison-20260913.md) uses six consecutive zero-momentum \(D_0\) steps. Let \(h_{\rm raw}=\theta\partial_\lambda\). Its square is zero and its graded anticommutator with a polynomial coefficient block of \(D_0\) is multiplication by its \(\theta\)-directional derivative. Each previous \(h_{\rm raw}D_0\) output is \(h_{\rm raw}\)-closed, so the six steps reduce to multiplying the first directional derivatives, with the exterior alternating signs. The six denominators are the nonzero accumulated degrees \(1,3,4,6,8,10\), independent of the chosen order of the six theta indices.

The exact calculation reads the archived blocks
\[
 BF^\top,\quad J,\quad BF,\quad HB,\quad H_2,\quad H_3
\]
in that order. For each quadratic block the derivative uses the two polarized slices pairing the new theta label with \(16\) and \(18\), the latter multiplied by \(i\). The relative \(HB\) row weights \(3\) and \(4\) are retained. All other omitted action and homotopy normalizations are **common nonzero scalars** for these six stages, not fitted coefficients. A subset dynamic program with 64 theta masks gives the Gaussian integer coefficient in these integer scales:
\[
 -5057100722995200+0i.
\]
It reduces to \(25044\) modulo \(65521\) with \(i=24297\). The five radicals \((1,2,4,7,14)\) pick this term with the standard exterior sign and leave the active \(\theta^{31}\). Higher \(\theta\) orders cannot cancel the resulting degree-one Euler coefficient. Thus \(R_Jw\ne0\). In particular \(a=R_0R_1R_2R_4R_7R_{14}\) with spectator dual to \(R_0\) has a nonzero signed right side \((\partial_\alpha a)w\) in the [exact annihilator column test](p05_full32_nonminimal_metric_annihilator_slice-20261203.md). The six-letter \(ax\) itself is still zero, so its actual gauge preimage is zero.

## One cubic-compatible construction for all high-word rows

The nonzero row excludes \(v=0\); it does not exclude a correction. For the single nonisotropic transverse null rotation \(N\) of the metric Jordan test, use the spectator-spinor tensor convention for \(\Theta\) and \(v\). The even operator \(\mathcal N\) acts by the ordinary tensor derivation: geometric \(N\) on the cochains and the spin action on the spectator. In the Majorana or pinned frame, \(N\) has rank 16 on spinors and square zero; \(N\) maps the active label half isomorphically onto the radical half. Thus on the **coordinate** doublets for \(\lambda,\theta\) the radical coordinate is the low vector and an active coordinate is the high vector. On the spectator spinor doublet a radical label is high. In each doublet normalize \(z_h=\mathcal N z_l\), so \(\mathcal N z_h=0\); this only uses an invertible constant matrix on the fixed transverse rotation.

Take the part of the raw universal tensor \(\Theta x\) with **six radical theta factors**. It has three active lambda factors and a high (radical-label) spectator. In each expanded monomial select four of those six low theta factors, pair three with the three high lambda factors and one with the high spectator factor. Replace each ordered product of a high factor \(a_h\) and a low theta factor \(b_l\) by
\[
 a_h b_l-a_l b_h .
\]
Use the same surrounding exterior order, with the monomial's original sign. Each replacement is killed by \(\mathcal N\). The two remaining low theta factors are the only non-invariant factors other than already-high factors, so the completed monomial is killed by \(\mathcal N^3\). The original monomial is precisely its six-radical-theta part. Every other term has fewer radical theta factors. This uses finite polynomial operations on an ambient lift, then restriction to the pure-spinor ring. The top coefficient is unchanged modulo the actual ideal, and no denominator in lambda or inverse momentum norm has been introduced.

Sum these completions and take its class \(v\) in \(W\). It satisfies \(\mathcal N^3 v=0\) even before passage to \(U\). Since the difference from \(\Theta x\) has radical theta degree at most five, every charge word with at least six radical factors kills that difference. For such a word \(a\), \(ax=0\), so
\[
 a v=[a\Theta x]_W=(\partial_\alpha a)w .
\]
Active factors preserve the radical theta degree, so this includes the sixth radical ideal power with arbitrary active-matrix coefficients. Thus the same \(u=-[\Theta x]+v\) solves the literal cubic column and **all** these inhomogeneous high-word conditions, not just the nonzero row or its ambient gravitino projection. The construction does not address any annihilator relation of smaller radical order or produce a common covariant family for the nine rotations.

[Exact coefficient receipt](p05_full32_nonminimal_metric_five_radical_euler-20261203.json) |
[Coefficient replay](../../../scripts/offshell11/p05_full32_nonminimal_metric_five_radical_euler.py).
