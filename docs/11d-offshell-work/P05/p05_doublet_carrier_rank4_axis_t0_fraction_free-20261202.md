# Fraction-free quartic arithmetic over the axis divisor

The prescribed rescaling gives an **exact fraction-free circuit on the same localized H scheme**. The bounded split-prime run reached the full joined-graph determinant over \(R=0\), without any rational coefficient expansion. It **did not reach either left equation** \(g_4,g_5\). The measured blocker moved from right-coordinate recovery to growth in the H coefficient arithmetic.

## Scaled quartic and homogeneous right recovery

Write
\[
 E=a\ell^4+b\ell^3+c\ell^2+d\ell+e,\qquad u=a\ell.
\]
The new monic relation is
\[
 u^4+b u^3+a c u^2+a^2d u+a^3e=0.
\]
On \(a\ne0\) the coordinate matrix from \(1,u,u^2,u^3\) to \(1,\ell,\ell^2,\ell^3\) is \(P=\operatorname{diag}(1,a,a^2,a^3)\). Let \(A=x_1+2x_2+3x_3\), \(\Lambda=a\lambda_1(u/a)\), and \(\mathcal M=a^2\lambda_0(u/a)\); these are polynomial in \(u\) because \(\lambda_1,\lambda_0\) have degrees at most one and two. The polynomial right normal is
\[
 Y=(4a\Lambda,\ (u-aA)\Lambda+5\mathcal M,\ -4\mathcal M,\ 16a\Lambda).
\]
This multiplies the requested homogeneous normal by \(a^2\). In the normalized chart, \(Y=s\,y\) with \(s=4a\Lambda=4a^2\lambda_1\). Thus \(s\) is a unit in the quartic algebra wherever \(a\) and the old lambda norm are units. No graph, response or scale norm is inverted. As before, vanishing of the lambda norm can arise on another sheet and is not a physical exclusion.

## H equations, rank frame and units

Both chosen response cofactors use one right profile column. Under \(Y=s\,y\) they scale by \(s\). The graph stacks scale by \(s\), the graph determinant by \(s^4\), the amplitude input columns by \(s^2\), the left deviation by 1, and the right deviation by \(s\). The four columns of the cleared \(S^\#\) therefore scale by \(s^6,s^4,s^6,s^5\). Its determinant becomes \(s^{21}D_H\). Its chosen scale cofactors acquire factors \(s^{15},s^{17},s^{15},s^{16}\), and the right weight of the raw reciprocal equation also acquires one factor of \(s\). Thus the new reciprocal test is \(s^{32}Q_H\).

The transformed joint multiplication map is
\[
 P^{-1}[\,M_{s^{21}}M_D\quad M_{s^{32}}M_Q\,]\operatorname{diag}(P,P).
\]
Both the outer basis change and the two column block multipliers are invertible on the overlap, so the full rank-at-most-three determinantal ideals agree. On the old rank-three patch and its rank locus, \(I=\operatorname{im}M_D\) has the basis \(D,\ell D,\ell^2D\), and is stable under every algebra multiplier. The scaled basis \(s^{21}D,u s^{21}D,u^2s^{21}D\) is another basis of the same submodule. Consequently the selected pivot transforms by
\[
 \delta'=a^{-3}\delta\,\det(M_{s^{21}}|_I).
\]
The multiplier is a unit, and the inverse basis change proves the converse on the new rank-three locus. The two pivot opens therefore agree on the rank scheme; no use is made of equality of the two minors off that scheme. The two scalar bordered tests in the new frame are equivalent to the two old ones after the matched units are imposed. Equality of these localized ideals preserves the Jacobian rank condition at solutions.

The recovered-sheet tests \(x_3,h_{L,4},h_{R,4},\det T,w_1,w_2,w_3,w_4\) scale by the powers \(0,1,1,4,15,17,15,16\) of \(s\), so their zero loci are unchanged on the overlap. At the marked split point, the checker compares **both actual multiplication matrices** by the displayed change of frame, verifies the scale multiplier determinant is \(6\bmod13\), and obtains old/new pivots \(1/8\). It separately verifies the eight recovered units and a scaled left Jacobian determinant of \(7\bmod13\). Neither these checks nor the equivalence assume a separable quartic away from the existing chart.

## Bounded expansion over \(R\)

The coefficient probe used \(\mathbb F_{13}[x]/(\bar R)\), where the reduction of the axis resultant has unit leading coefficient in \(x_3\). It reduced in \(x_3\) after each multiplication or addition, and reduced the right coordinate by the scaled monic quartic. There were **no nonconstant coefficient inverses**. The three-equation target has 25,419 scalar nodes including \(R\); the two transformed test outputs alone use 25,418.

A short pilot completed the scaled quartic, all homogeneous right numerators and both response cofactors, and crossed its 22,000-term cap with a raw product of 29,843 terms (17,593 after reduction). The main bounded run allowed 45 seconds and a 300,000-term cap:

| Measured item | Result |
|---|---:|
| Scalar nodes completed | 10,320 / 25,419 |
| Largest reduced coefficient | 48,146 terms, degree 116 |
| Largest coefficient of the completed graph determinant | 29,259 terms |
| Last raw product / reduced coefficient | 59,322 / 34,060 terms |
| Last reduced degree | 98 |
| Wall time of the coefficient loop | 45.018 s |
| Approximate peak resident memory of the probe | 242 MB |

The quartic, all homogeneous right numerators, both response cofactors and the full joined-graph determinant materialized. The H tests, scale cofactors and both left tests did **not**. This is a measured coefficient-growth limit of this expansion, not a claim that either test is nonrepresentable. The exact fraction-free circuit is the reusable result. No ambient rational run was repeated and no solver was launched.

[Exact checker and emitter](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_t0_fraction_free.py) · [Marked overlap receipt](p05_doublet_carrier_rank4_axis_t0_fraction_free-20261202.json) · [Main bounded probe](p05_doublet_carrier_rank4_axis_t0_fraction_free-20261202.probe.json) · [Exact circuit](p05_doublet_carrier_rank4_axis_t0_fraction_free-20261202.circuit.json).
