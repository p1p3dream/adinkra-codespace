# Exact frozen curvature image on uniform momentum jets

20 November 2026. Let \(S=k[p_0,\ldots,p_{10}]\) in characteristic zero, \(\mathfrak m=(p)\), and \(B_N=S/\mathfrak m^N\). Use the full unchanged literal frame and independent scale, without a bound of 77 source columns. For the **selected curvature equations** \(E\), the reachable image on \(B_N\) is exactly
\[
\left\{(0,(p\wedge A_{N-2})\,\Omega,0):
        A_{N-2}\in S_{N-2}\otimes\Lambda^3 V^*\right\}
\]
for \(N\ge2\), and zero for \(N=1\). Here the entries are Riemann, four-form and Rarita curvature, and \(\Omega\) is the degree-32 PBW exterior word. These are genuine potential curls on a nonflat vertex base. They vanish on reduction to the next smaller uniform jet, do not describe propagating nonzero-momentum modes, and do not supply the missing \(K\). The selected equations here have the curled metric selector, not the two actual uncurled gravity laws.

## 1. Exact upper bound, independent of the frame

The uniform quotient keeps the entire homogeneous polynomial momentum space in every degree below \(N\). The Riemann curvature and Einstein equations have central order two. At every potentially contributing metric degree, the complete homogeneous Einstein equation holds in the polynomial ring. Ordinary nonnull Euler exactness forces the corresponding curvature to be zero. At larger metric degrees the curvature is zero by truncation. The Rarita curvature and Euler row have central order one, so the same reasoning kills all Rarita curvature. This uses the actual ordinary independent gauge images at nonnull momentum and coefficientwise polynomial uniqueness, not an assumption that the frozen source has those gauge arrows.

The four-form curl has order one, but Maxwell has order two on the potential. The same argument kills all four-form coefficients except possibly those of momentum degree \(N-1\), the curl of \(A_{N-2}\). The unchanged descendant now says \(D_\alpha G_4=0\) for all charges. A Clifford contraction adds one momentum and therefore vanishes on that last band. The common exterior-insertion annihilator is precisely the top PBW word \(\Omega\). The coefficient of that word is an actual \(p\)-wedge; \(p\wedge\) preserves PBW degree and the homogeneous degree below \(N\) is still polynomial. The curled metric selector has zero left and right sides because both gravity curvatures are zero.

With \(s_b=\binom{b+10}{10}\) for \(b\ge0\), and \(s_b=0\) for \(b<0\), the polynomial exterior Koszul resolution gives the exact reachable dimension
\[
165s_{N-2}-55s_{N-3}+11s_{N-4}-s_{N-5}.
\]
The first nonzero dimensions are **165, 1,760, 10,296, 43,680** at \(N=2,3,4,5\). These agree with the earlier independent potential calculation. In the parity-preserving fixed 77 ansatz from a spinor source, \(G_4\) has odd exterior parity and cannot reach \(\Omega\). Thus for **that** family the curled equations alone suffice to exclude curvature on all uniform jets. This does not assume the additional uncurled laws used in the [earlier parity-independent fixed-family proof](physical-fk-corrected-77-uniform-origin-20261120.md).

## 2. The literal full frame attains the upper bound

The new [literal degree-29 replay](../scripts/fk/seal_frozen_frame29_top_form.py) uses the two typed frame inputs 91 and 124 with equal coefficients, in the descending word missing charges \(0,1,2\). It has zero **literal** metric at momentum zero. For this complement the complete metric rank is 156 on 320 inputs, with all 164 exact kernel columns checked before the literal form replay. The selected combination has nonzero degree-32 three-form, with four rows \(-1744,-1744,1744,1744\) in the plan's common integer normalization. The independent descending-word replay reproduces every nonzero coefficient. Its strict gravitino at momentum zero vanishes because a further exterior insertion into the volume is zero.

The zero-metric subspace and its top three-form map are Lorentz invariant. Their nonzero image in the irreducible constant \(165=\Lambda^3 V^*\) is therefore the entire \(165\), without relying on the chosen complement to span the whole image. Multiply these actual frame representatives by any homogeneous momentum monomial of degree \(N-2\). All contractions beyond their leading exterior action add another momentum, as do the explicit \(pD\) terms of the three-form. Those corrections cannot survive the additional curl. Thus all \(p\wedge A_{N-2}\) in Section 1 are actual outputs, with zero Riemann and Rarita curvature. No arbitrary change to the source extraction or target gauge quotient is needed.

## 3. The independent uncurled target does not obstruct this form

The zeroth-order potentials of the metric-zero frame witness satisfy both uncurled gravity laws at zeroth order. At first order, independently of the typed source, the same three-form sector admits potentials satisfying **both actual uncurled gravity laws with zero residual**, not just modulo the images of gradients.

For the constant form \(A=e^0\wedge e^1\wedge e^2\), set \(A_0=A\Omega\) and \(h_0=\psi_0=0\). Work over \(B_2\). The reverse gravity equation fixes the order-one gravitino of degree 31 by the full flux \(p\wedge A\); exterior insertion from degree 31 into the 32 charge slots of the volume is an isomorphism. The forward equation then fixes a metric of degree 30. Its verified coefficients reconstruct all insertions simultaneously: each charge-index pair yields the same metric with the required exterior sign, and every coefficient of the forward defect is zero. These are eleven coefficients in a single polynomial momentum band, not eleven independent directional solutions with different constant forms. The connection term vanishes here because \(h_0=0\) and \(p h_1=0\) in \(B_2\). Nonzero flux occurs in eight of the eleven coefficients.

The projection of the independent target solution onto the constant three-form is invariant, so the one explicit nonzero solution gives all 165 directions by covariance. Multiplication by the degree-\((N-2)\) monomials sends these first-order solutions into \(B_N\), keeping the same physical curl. This identifies the complete independent **uncurled gravity** curvature image on uniform jets.

[Literal frame-29 receipt](../results/fk_eq40_20261031/physical-fk-frozen-frame29-top-form-20261120/sealed.json) and [independent field coefficients with full gravity residual replay](../results/fk_eq40_20261031/physical-fk-frozen-uniform-curled-image-20261120/sealed.json).

## 4. Strict derivative relation on the independent target

The same class also survives when the strict derivative relation between the independent three-form and gravitino is imposed. In the normalized variables of Section 3, the exact condition is
\[
T^2 C^{-1}d A=(72+18WT)v .
\]
For its degree-31 coefficient at first momentum order, the two contributions on the left are the Clifford contraction of \(A_0\Omega\) and the exterior insertion into the degree-30 piece of \(A_1\). The [exact lift calculation](../scripts/fk/seal_frozen_uniform_strict_target_lift.py) authenticates the global contraction against the fixed null brackets and uses the complete insertion matrix in each required binary-signature sector.

The original zero-defect representative of Section 3 is not required to meet the derivative relation by itself. The elimination takes the cokernel of the form correction and adds the ordinary gravitino gradient \(p\epsilon\), using one common \(\epsilon\) across all eleven axes. The resulting quotient map has rank 10. An exact solution uses nine entries of \(\epsilon\) and 3,353 coefficients in \(A_1\). The correction has zero curl because \(p A_1=0\) on \(B_2\). The two gravity defects are now actual ordinary gradients, with one common parameter for each law, as verified directly in all eleven momentum coefficients. All three curvatures are unchanged. Covariance and multiplication by degree-\((N-2)\) monomials give the entire independent uniform-jet curvature image with this relation imposed.

This section is the independent target witness. The [separate literal typed-source continuation](physical-fk-frozen-origin-strict-typed-lift-20261120.md) lifts its positive-order metric and form through the frozen frame and scale. It also proves that imposing the optional uncurled form law kills the whole curvature image on every uniform jet, even independently of the typed source. Neither result is a source gauge arrow.

[Strict derivative relation and explicit gravity residual receipt](../results/fk_eq40_20261031/physical-fk-frozen-uniform-curled-image-20261120/strict-target-sealed.json).
