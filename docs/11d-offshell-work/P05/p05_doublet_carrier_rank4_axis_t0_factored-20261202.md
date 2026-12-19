# Factored H solve in the four-coordinate fixed-parameter chart

At \(t=0\), the four-coordinate chart \((x_1,x_2,x_3,\ell)\) with \(\lambda_1\ne0\) has a verified factored H presentation. It additionally gives a **generic degree-four right profile separator over the left \(R\)-divisor**. The H-and-Jacobian-open finite algebra has **not** been enumerated: neither coefficient probe returned a basis. This does not give a separating eliminant for H lifts across different left points.

## The resultant chart and its profile fibres

Use \(y_3=4\) and \(y_1=(\ell-x_1-2x_2-3x_3-5v)/4,\ v=y_2\). The two profiles are \(f=a v^2+b v+c,\ g=d v^2+e v+f_0\). Write \(\lambda_1=ae-db,\ \lambda_0=af_0-dc\) and \(n=bf_0-ec\). The exact identities are
\[
 ag-df=\lambda_1v+\lambda_0,\qquad
 bg-ef=-\lambda_1v^2+n.
\]
The coefficient matrix for these combinations has unit determinant \(\lambda_1\) on the chosen open. After eliminating \(v\), the profile equations are equivalent **as an ideal on that open** to
\[
 E=\lambda_0^2-\lambda_1 n=0,\qquad v=-\lambda_0/\lambda_1.
\]
No root at infinity is silently used on this open. The direct circuit stores \(E\) and the linear recovery equation. The gated circuit uses the same ideal presented by the two lower-degree profiles and the \(\lambda_1\) unit, with \(v\) a uniquely defined auxiliary quantity. The pure-axis resultant \(R(x)=0\) is preserved in both circuits. In the gated version its three intermediate binary subresultants are stored rather than squared after expansion.

As a polynomial in \(\ell\), \(E\) has degree at most four. At the archived split left point \((1,12,9,2)\), the residue values are
\[
 E=-6\ell^4-\ell^3+4\ell^2+3\ell,\quad
 \lambda_1=6\ell+6,\quad \lambda_0=-3\ell^2+\ell-6.
\]
The leading coefficient, discriminant and resultant with \(\lambda_1\) are units there. This proves that generically on the characteristic-zero \(R\)-divisor the four profile roots are distinct and all four are in the \(\lambda_1\ne0\) reconstruction chart. More explicitly, the product of those three left coefficient tests defines an open with this degree-four property. Lifts outside it need separate handling. The conclusion counts profile roots over one left normal, not H solutions of varying left normal.

## Factored H and scale equations

Normalize each response by its fourth entry. On the two archived three-square profile pivots, three linear rows solve each normalized response and the profile determinant ensures the fourth. Let \(A_i\) be the appropriate amplitude column and let \(Y_i=s_iA_i h_i-t_iC_i\), with normalized middle deviations. The chart requires \(x_3\ne0\); the right middle denominator is \(4\). We fix \(t_R=1\) and keep \(s_L,t_L,s_R\) as variables with
\[
 s_R=s_Lt_L,\qquad s_Lt_L\ne0 .
\]
To avoid H cofactors and a full graph inverse, keep only the two-row dual \(D\) defined by
\[
 D T=[I_2\ \ 0],\qquad \det T\ne0 .
\]
These eight bilinear equations determine \(D\) uniquely. The common outer table is \(O=Y_L+G_L D(Y_R-Y_L)\). Its four TN equations are imposed directly. The gated input also stores the two amplitude offsets \(D A_L,D A_R\) in four scalar wires, so these contractions stay factored. No H scale cofactor is expanded in either input.

The first three selected H rows solve the three scale variables on their three-square pivot. Once that pivot is inverted, the fourth row and reciprocal equation are the old two raw H equations after an invertible change of normalization. The profile and graph wires are unique. Hence on this pivot open the square sparse Jacobian has full rank exactly when the five-coordinate normal Jacobian has full rank. This follows by block elimination: the recovery, profile, graph, normalization and scale blocks have unit diagonals or the stated unit pivots. The code checks the previously marked residue directly: both sparse inputs vanish there, their square Jacobians have ranks 29 and 38 respectively, and the chosen H scale pivot is \(5\bmod13\) in both.

The diagnostic solve inputs invert the two response pivots, \(\lambda_1\), \(\det T\), \(x_3\), and \(s_Lt_L\). They do **not** pretrim the selected H-scale pivot or the normal Jacobian. Thus they are coefficient envelopes until those tests are applied. A dimension or length from an untrimmed envelope would not automatically count the desired finite open. Neither \(\lambda_1=0\) nor the chosen H-scale and Jacobian boundaries are declared empty; additional normalization charts are also not covered.

## What the two fixed-fibre probes reached

| Input | Variables | Equations | Maximum degree | Terms |
|---|---:|---:|---:|---:|
| Direct resultant, split prime 13 | 29 | 29 | 12 | 4,673 |
| Factored gates, characteristic zero | 38 | 38 | 5 | 1,437 |

The split-prime slimgb trace completed an 8,129-row batch with 63,072 irreducible and 83,211 reducible monomial columns and rank 2,712, then entered a 10,000-row batch. The exact gated input passed its small degree-two and degree-three batches and continued into repeated degree-four batches. No basis, Jacobian-trimmed quotient, multiplication matrix or H separator was returned. The concrete blocker is again critical-pair fill-in, **not** construction of a graph or scale adjugate. These are scoped fixed-parameter probes; the earlier global jobs were not restarted or duplicated.

[Generator and static audit](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_t0_factored.py) · [Receipt](p05_doublet_carrier_rank4_axis_t0_factored-20261202.json) · [Split direct input](p05-axis-t0-factored-direct-f13.sing) · [Exact gated input](p05-axis-t0-factored-gated-qi.sing).
