# The physical four-form distinguishes the two nonnull auxiliary branches

19 November 2026. A nonzero timelike response does not imply a regular continuation of the selected massless curvature. This test starts with the actual normalized physical four-form of the frozen null source, holds its ordinary Bianchi identity, and asks whether the same physical value extends in a normal direction.

The branch retaining both small first-order relations fails at the first normal step. The branch retaining only \(\mathbb S_4\) passes that step, with a unique correction in the normalized invariant column, but **no all-orders regular lift exists**. The latter obstruction follows from the full nonnull kernel representation, not from extrapolating finitely many residuals. Among the previously classified homogeneous-relation releases, a regular physical continuation must release \(\mathbb S_1,\mathbb S_3,\mathbb S_4\). Whether keeping just \(\mathbb S_0\) gives such a continuation is still open.

## The exact normal line and the four exhaustive correction columns

Use \(p_*=(1,1,0,\ldots,0)\), \(N=(1,-1,0,\ldots,0)\), and \(p(t)=p_*+tN\), so \(q=p^2=-4t\). The literal Clifford matrix gives sixteen constant active unit squares and sixteen radical squares proportional to \(t\), after removing a common phase. The two blocks do not mix. Represent a closed four-form by \(p(t)\wedge A(t)\) with \(A(t)\) using only the nine transverse directions and \(N\). This is an exact regular chart because \(p(t),N\) have constant nonzero determinant in the two-plane.

It suffices to work in one minimal active Clifford column, keeping all radical exterior words. The physical value is the normalized invariant vector in the transverse three-form part tensored with the active module and the top radical volume. The actual \(44,84,128\) tensors used below come from the independently checked physical equation complex. The direct Cartesian check gives zero on all 36 transverse rotation generators for each tensor. If a solution lifts this value, averaging the Taylor coefficients over the reductive transverse group gives an invariant solution with the same value. Equivalently, take the trivial isotypic component.

In the combined boost and normal grading the vacuum momentum \(p_*\) has weight \(+2\), \(N\) has weight \(-2\), and \(t\) has weight 4. Each active derivative has weight zero and each radical derivative weight 2. The \(C^{-1}\)-converted spinor coefficient of an active derivative has boost weight \(+1\), and that of a radical derivative has weight \(-1\), so spinorial differentiation raises the combined weight by one. Clifford projection commutes with this grading. The normalized potential starts at weight 32. At order \(t^j\) the transverse potential must have radical degree \(16-2j\), and the longitudinal potential must have radical degree \(17-2j\). Other coefficient types cannot cancel these rows.

For \(j=1\) this gives precisely four invariant directions:

1. Transverse: contract the tracefree metric 44 with the radical three-form 84 into a three-form.
2. Transverse: act on the physical 84 by the radical two-form 36.
3. Transverse: take the nine-dimensional Hodge dual of the exterior product of the physical 84 and the radical 84.
4. Longitudinal: couple the physical gamma-traceless vector-spinor 128 with the radical spinor and take the two-form.

The first three are the invariant tensors in \(84\otimes(44\oplus84)\otimes(\Lambda^2\mathbf {16})\), where \(\Lambda^2\mathbf {16}=36\oplus84\). Ordinary contractions and the transverse volume give the listed multiplicities. The fourth has multiplicity one: the two ordinary gamma couplings from \(V_9\otimes\mathbf {16}\otimes\mathbf {16}\) to a two-form lose the one in the gamma trace. An independent signed-Weyl character count gives \(3+1\) invariant columns. The four literal columns are linearly independent, as witnessed by their full-rank \(\mathbb S_1\) correction responses. This establishes completeness of the repair space, not just the failure of a chosen four-term ansatz.

## First-normal ranks and actual lift

In the expansion of \(\Pi_r D(t)[p(t)\wedge A(t)]\), the first-order forcing consists of the radical Clifford contraction on the top degree and the change of the exterior momentum factor. The zero-order literal residual is exactly zero in every tested channel. The four exact correction columns and the forcing were projected using the Cartesian integer \(WT\) operator. Complete Hermitian row Grams were accumulated over signed integers, with checked bounds, and reduced over the rationals. Independent sparse-map and streaming accumulation agree byte for byte.

| Retained relation channels | Correction rank | Rank with physical forcing | Result |
|---|---:|---:|---|
| \(\mathbb S_0\) only | 1 | 1 | Exact solution |
| \(\mathbb S_1\) only | 4 | 5 | No lift even to \(t^2=0\) |
| \(\mathbb S_4\) only | 4 | 4 | Unique exact correction in the invariant grading |
| \(\mathbb S_0,\mathbb S_1\) | 4 | 5 | No lift |
| \(\mathbb S_0,\mathbb S_4\) | 4 | 5 | No lift |

In the displayed column order and with \(p(t)=(1+t,1-t,\ldots)\), the exact \(\mathbb S_4\)-retained correction is
\[
                          (-2,\ 0,\ 1,\ 3/2).
\]
For \(\mathbb S_0\) alone, one exact correction is \((0,1/18,0,0)\). These are genuine corrections to a closed potential; no inverse momentum was used. A componentwise positive Hermitian Gram ensures that the rational identity kills every original residual row, not just the tested row combinations. For a negative result, the strict augmented rank increase excludes even complex scalar combinations. Right multiplication by the constant active Clifford algebra extends either positive lift to every polarization of the physical four-form. Conversely any physical lift in the negative branch can be composed with a constant active right coefficient to recover the normalized column, which has just been excluded.

## Why the \(\mathbb S_4\) branch cannot reach all orders

On the punctured normal line the active and normalized radical Clifford algebras both have 16 nondegenerate generators. They give the factorization
\[
    \mathcal A \simeq \operatorname{End}(H_{\rm act})
                      \otimes\operatorname{End}(H_{\rm rad})
\]
after a scalar extension that splits the radical algebra. The ordinary ungraded tensor factorization is obtained by multiplying the radical generators by the active volume operator. This operator is invariant under transverse rotations. Both \(H_{\rm act}\) and \(H_{\rm rad}\) have the Spin(9) character \(44\oplus84\oplus128\), since the two underlying sixteen-dimensional charge blocks are equivalent Spin(9) spinors. In particular neither minimal Clifford module contains a transverse singlet.

Hold fixed one active **right** column. The quotient carrier on the punctured line is then \(H_{\rm act}\otimes H_{\rm rad}\otimes H_{\rm rad}^*\). The first two factors together are a minimal module of the full nonnull 32-charge algebra. Retaining only \(\mathbb S_4\), the [exact timelike kernel theorem](physical-fk-selected-closed-fourform-channel-gate-20261119.md#exact-attaining-witnesses) gives exactly two left solution vectors. Both are invariant already under the timelike stabilizer Spin(10), hence under its common transverse Spin(9). The entire solution module in this active right column has transverse type
\[
                                 2\,H_{\rm rad}^* .
\]
It has **no** invariant vector. This holds over the formal fraction field as well: the timelike normal forms are related by the Lorentz transformation in the momentum two-plane and a common dilation, neither of which changes the transverse group. A regular or formal Taylor lift of the normalized physical column would have a nonzero invariant component with the given leading value. That invariant would survive in the fraction field because the ambient polynomial or formal PBW carrier is free over the normal base. This is impossible.

This rules out the smaller nonnull release even though it passes the first-order calculation. Retaining \(\mathbb S_1\) is already impossible at the first normal step, and retaining \(\mathbb S_3\) excludes every nonnull solution by the timelike result. Thus any actual regular continuation in this class must release all of \(\mathbb S_1,\mathbb S_3,\mathbb S_4\). Their combined relation-space dimension is 9,120. This is a necessary condition for a physically matched four-form, not a count of independently required auxiliary fields or proof that a full formulation exists.

## Finite next calculation

The boost grading cuts the full invariant line to \(t^0,\ldots,t^8\) on the source. There are **80 correction coefficients** after the fixed normalized input. The independent signed-character counts give **56 \(\mathbb S_0\) rows** and **424 \(\mathbb S_4\) rows**. No output after \(t^9\) can occur: the minimum external spinor-four-form boost weight is \(-3\) and the radical degree is nonnegative. The exact \(\mathbb S_4\) obstruction therefore appears in the finite range after the successful \(t^2=0\) reduction and by \(t^{10}=0\); its first occurrence is not yet located. For \(\mathbb S_0\), constructing the remaining invariant bases and evaluating the 56-row system will decide the full normal line. The current first-normal witnesses do not resolve that system or the full frozen \(F,K\).

[Literal normal operands and proof receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-selected-physical-fourform-normal-gate-20261119/).
