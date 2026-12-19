# The marked finite fibre at \(t=0\)

There are two different fibres. The **whole five-equation affine fibre** at \(t=y_3-4=0\), with its five-square Jacobian inverted, is finite and reduced. Its exact length and a separating polynomial for the whole fibre were not computed. Over the **exact marked left point**, the right profile fibre is completely determined: it has degree four, the proposed \(\ell\) separates all four roots, and the H equations leave **exactly one** point. This does not identify a factor of the whole fibre or a global component.

## Whole fixed-parameter fibre and the elimination limit

In \(x_0=y_0=1,\ y_3=4\), specialize the five literal equations of 141847bc:
\[
 F_0,F_1,D_H,Q_H,R=0.
\]
On their common zero locus the five-square Jacobian is the fibre Jacobian, with respect to \(x_1,x_2,x_3,y_1,y_2\). Inverting it leaves only isolated smooth points. Since this is a finite-type affine scheme of dimension zero, the resulting characteristic-zero algebra is finite and reduced. The marked point has determinant \(8\bmod13\) and local length one. The multihomogeneous Bézout count for all isolated points of the five projective equations plus \(y_3=4y_0\) is at most 270,144. This is an upper bound on the Jacobian-inverted whole affine fibre, not a computed length or a flatness result in \(t\).

The staged compiler specializes \(t\) **before** building the graph adjugate. In the split-prime diagnostic the base equations had 53, 54 and 143 terms. Their block-order standard basis did return, in 239.61 seconds, with 41 generators and affine dimension two. The four reduced H columns then had 16,227, 6,683, 14,007 and 6,550 terms. The bounded probe was stopped in the next step, the reduction of the three-square scale cofactors. Neither the two H polynomials nor a complete fibre basis, Jacobian saturation or square-free full eliminant was returned. A graded-order base-only diagnostic did not return its base within its 75-second window. These split computations supply concrete bottleneck data, not characteristic-zero fibre counts. The other, prior solver jobs were left untouched.

## A complete multiplication-matrix certificate over the marked left point

Keep \(y_3=4y_0\), and now also fix the **characteristic-zero left point selected by the Hensel lift** of 724244e5. Its reduction is \(x=(1,12,9,2)\). The left profile pivots are \(9,11\bmod13\); hence the integral right profile algebra on this subfibre is finite free of rank four, with basis \(1,y_1,y_2,y_2^2\). Indeed the monic profile reducers have leaders \(y_1^2,y_1y_2,y_2^3\), with unit coefficients throughout the marked integral fibre. The leading binary profiles are coprime, so the corresponding projective fixed-\(t\) right slice has no points at \(y_0=0\).

In that basis the residue multiplication matrix of \(\ell=x_1+2x_2+3x_3+4y_1+5y_2\) is
\[
 \begin{pmatrix}10&2&2&3\\4&9&4&4\\5&6&4&7\\0&3&9&5\end{pmatrix}.
\]
Its square-free characteristic polynomial is
\[
 u^4-2u^3-5u^2+6u=u(u+2)(u-3)(u-1)\quad\bmod13 .
\]
The residue shape relations are \(y_1=-5u^3+2u^2-5u+6\) and \(y_2=4u^3+u^2-u+1\). All four geometric profile roots have been accounted for by this degree-four computation. In the marked integral algebra the discriminant is a unit: the four factors lift separately and \(1,\ell,\ell^2,\ell^3\) remain a basis. Thus the exact integral characteristic polynomial and cubic coordinate readouts give a shape presentation on the marked subfibre. The receipt records the four Hensel lifts and the monic polynomial modulo \(13^{12}\), but finite freeness and the square-free reduction, not that finite precision, certify separation and completeness.

| Right residue | \(\ell\bmod13\) | Raw \((D_H,Q_H)\bmod13\) |
|---|---:|---:|
| \((1,4,11,4)\) | 3 | \((2,3)\) |
| \((1,6,1,4)\) | 0 | \((0,0)\) |
| \((1,11,5,4)\) | 1 | \((9,9)\) |
| \((1,12,1,4)\) | 11 | \((4,3)\) |

In the three unmarked factors \(D_H\) is a unit, so no point on any of them lifts to the H fibre at this exact left point. The marked factor contains the exact Hensel solution already constructed from all five equations; its Jacobian is a unit. Hence the exact right-profile subfibre has length four and the H subfibre has length one. This rules out alternate right roots only **at that exact marked left point and \(t=0\)**, not elsewhere on the H-image curve.

## A smaller exact chart for a subsequent whole-fibre attempt

The emitter can form a four-variable projected profile chart. Substitute \(y_1=(\ell-x_1-2x_2-3x_3-5y_2)/4\), and write the two right profiles as \(a y_2^2+b y_2+c\) and \(d y_2^2+e y_2+f\), with coefficients in the left coordinates and \(\ell\). Set \(\lambda_1=ae-db,\ \lambda_0=af-dc\). With \(\lambda_1\) inverted the two profiles are equivalent to their binary resultant and the triangular recovery \(y_2=-\lambda_0/\lambda_1\); then \(y_1\) follows from \(\ell\). At the marked residue the two coefficients are \((6,7)\). The remaining equations on this chart are \(R,D_H,Q_H\) and the Jacobian unit test, using the recovered right normal. No elimination after this substitution has been finished. The complementary \(\lambda_1=0\) locus cannot be discarded, and neither this recovery nor the marked subfibre shows that \(\ell\) separates **different** left sheets.

The fixed-fibre diagnostics were confined to this task; no global solve was launched or restarted. The exact marked-subfibre checker uses the FLINT Python bindings with its marker-profile mode.

[Emitter and checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_t0_fibre.py) · [Receipt](p05_doublet_carrier_rank4_axis_t0_fibre-20261202.json) · [Fixed-fibre compiler trace](p05-axis-t0-f13-compile.log).
