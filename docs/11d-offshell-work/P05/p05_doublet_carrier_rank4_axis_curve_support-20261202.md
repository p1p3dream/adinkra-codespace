# Finite support bounds on the certified H-axis curve

The characteristic-zero H-and-\(R\) curve through the lifted archive point \([2134,1024]\) now has a concrete projective enclosing system and an explicit left-only polynomial cutting its exceptional rank support. This gives a **finite, conservative upper bound**, not a root list. The pivot-open support has length at most **1,413,734,272** on the normalization of the projected curve. The separate left axis/pivot boundary has length at most **3,673,024**. Neither bound depends on identifying this component with the earlier witness-two component.

## Identify the component by a literal five-equation enclosure

Use \((x,y)\in\mathbb P^3\times\mathbb P^3\). Let \(F_k=\det M_k\) be the two profile equations. Choose row 4 of each \(\operatorname{adj} M_k\) as the response \(h_k\). This is the cofactor row for the archived profile pivot with the fourth response component normalized. Both rows have bidegree \((2,1)\). Construct \(T=[G_L\ G_R]\) and \(Y_i\) using these polynomial responses and the **raw** middle pair \(z_i=(-n_{i,3},n_{i,2})\). Let \(S^\#\) be the four TN rows of the twelve-row circuit, using \(\operatorname{adj} T\) instead of \(T^{-1}\). Take \(w\) to be column 4 of \(\operatorname{adj} S^\#\).

The two scalar H equations on this open are
\[
 D_H=\det S^\#=0,\qquad
 Q_H=-x_3w_1w_2+y_3w_3w_4=0.
\]
The factors \(x_3,y_3\) are necessary in this **raw** circuit. If \(h_i=d_i h_i^{\rm norm}\), the raw scales \(s_i,t_i\) become \(d_i s_i\) and \((z_{i,0}/d_i)t_i\) in the normalized response/direction chart. The product in that chart is therefore \(z_{i,0}s_i t_i\). Graph clearing itself changes all columns by the common \(\det T\) after the same row and variable scalings. On the chart where the specified adjugate column is nonzero, \(D_H=0\) makes it the scale line. This proves equivalence to the archived normalized H equations near the certified point, not just equality of zeros in the split fibre.

The five equations and their bidegrees are

| Equation | Bidegree |
|---|---:|
| \(F_0,F_1\) | \((2,2)\) each |
| \(D_H\) | \((41,21)\) |
| \(Q_H\) | \((62,32)\) |
| \(R\) | \((8,0)\) |

In particular, \(\det T\) has bidegree \((8,4)\); the four columns of \(S^\#\) have bidegrees \((12,6),(9,4),(12,6),(8,5)\). The reciprocal polynomial has bidegree \((62,32)\) on both sides. The checker linearizes the raw equations independently at the archived split point. Together with \(R\), their five-square pivot is \(1\bmod13\), their scale cofactor is \(10\bmod13\), and their tangent space agrees with the archived normalized one. The algebraic Hensel point specified in 6e65a4d7 therefore determines a unique geometric curve component of this enclosure. Its closure need not be the whole five-equation variety; other components and higher-dimensional pivot strata may occur.

Write \(L,T'\) for hyperplane classes on the two normal spaces. Intersect a generic left hyperplane with the identified curve. Every such intersection point off the other components is isolated in the five equations plus that hyperplane. Multihomogeneous Bézout bounds the count, with multiplicity, by the coefficient of \(L^2(T')^3\) in
\[
 (2L+2T')^2(41L+21T')(62L+32T')(8L).
\]
This is 126,656. The right analogue is 270,144. If \(\Gamma\) is the projective left image, \(\deg\Gamma\le126656\) since the projection is generically finite on this curve. No generic projection degree of one is assumed.

## A degree-11,162 polynomial for the enlarged rank cut

The following homogeneous coefficient determinant implements a necessary condition on the good left chart; no matrix with symbolic left coefficients is expanded.

* Work in the space of homogeneous right polynomials of degree 38, dimension 10,660. Include the 149 selected raw minor multiples of 6e65a4d7 and the three sections \(y_0^{38},y_3y_0^{37},y_3^2y_0^{36}\). The latter complement the three-jet at the pure axis. The 149 columns have total left degree 5,686; the three complements are constant in \(x\).
* Let \(c_0,c_1\) be the \(y_1^2\) coefficients of \(F_0,F_1\). Form \(D_0\) by appending all 9,139 degree-36 multiples of \(F_0\) and the \(F_1\)-multiples whose monomials are not divisible by \(y_1^2\). This appends 10,508 columns in all. On \(c_0\ne0\) and the profile pivot open these columns span the degree-38 profile ideal. Indeed the two profiles form a regular sequence there, and a syzygy forces the coefficient of \(F_1\) to be in \((F_0)\); no nonzero polynomial on the chosen monomials lies in that principal ideal. The square determinant \(D_0\) has degree 26,702.
* Exchange the two profiles to construct \(D_1\). In degree 36 the Koszul syzygy columns are the 7,770 multiples of \((-F_1,F_0)\) by degree-34 monomials. Projecting these columns to the omitted block of degree-36 monomials divisible by \(y_1^2\) gives triangular determinants \(c_0^{7770}\) and \(c_1^{7770}\), up to sign. This is just a change of frame in the presentation of the same profile ideal, so
  \[
  D_0\,c_1^{7770}=\pm D_1\,c_0^{7770}.
  \]
  The two homogeneous quadratic coefficients are coprime, certified at the degree-preserving split reduction. Thus
  \[
  N(x)=D_0/c_0^{7770}=\pm D_1/c_1^{7770}
  \]
  is a **polynomial** of degree 11,162, not an exclusion by dividing a minor by \(R^3\). When the old profile pivots are good, at least one of \(c_0,c_1\) is nonzero, so the expression remains a valid test after a change of those two frames.

On the good \(R\) chart, an additional regular right root forces the enlarged rank to be at most 148. Then the 149 named minor columns have rank at most 148 modulo profiles, and adding three jet complements cannot fill the 152-dimensional quotient. Hence \(N=0\) is necessary. At the archived algebraic Hensel point, the 149-square minor is a unit and the three complements are independent modulo its columns by the three-jet tests. Thus \(N\) is a unit there and does not vanish identically on \(\Gamma\).

Pulling the nonzero section \(N\) back to the normalization of \(\Gamma\) bounds the length of its zero divisor by \(11162\cdot126656=1413734272\). This is a bound on the finite enclosure of the pivot-open exceptional support, not on the length of an uncomputed ideal of simultaneous rank minors. Other minors can only shrink the set.

## Keep the boundary separate

The bad left projection chart is enclosed by
\[
 x_0\,\Delta\,L_1\,J_{\rm axis}=0 .
\]
Here \(\Delta\) is the old profile pivot product of degree 12, \(L_1\) is the degree-four axis linear-eliminant coefficient, and \(J_{\rm axis}\) is the degree-12 numerator of the axis profile Jacobian. With \(L_1\ne0\), the unique pure axis root is finite, even if the first binary leading coefficient vanishes; \(J_{\rm axis}\ne0\) supplies the smooth right chart needed for the three-jet. The displayed boundary polynomial has degree 29 and is nonzero at the same lifted point, so its support on \(\Gamma\) has length at most \(29\cdot126656=3673024\). These points are **not** excluded by the rank cut. The right normal of a regular candidate may itself be at infinity; the homogeneous rank test on the good left chart already handles that. Singular H fibres and changes of the chosen H envelope pivots are not classified by the point bound.

The bound is intentionally generous. No roots, exceptional fibres, or additional H components have been enumerated. The replay uses an exact infinitesimal linearization and polynomial degree/gcd checks, not a fresh fixed-left scan or a full-chart elimination.

[Checker and exact curve emitter](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_curve_support.py) · [Receipt](p05_doublet_carrier_rank4_axis_curve_support-20261202.json).
