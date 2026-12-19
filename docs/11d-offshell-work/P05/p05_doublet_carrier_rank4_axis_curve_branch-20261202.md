# Exact local branch and a measured global reconstruction obstruction

The curve through archive point \([2134,1024]\) has a **certified single henselian branch** with parameter \(t=y_3-4\). It is the unique local geometric component through the lifted point. The formal branch was calculated through \(t^{2047}\) modulo \(13^{12}\), but this truncation is not being used to assert a global factor. Exact rank tests rule out the small bidegree reconstruction windows below. No global primitive-element certificate or projective component ideal was recovered.

## A finite henselian presentation, distinct from the truncation

Write \(z=(x_1,x_2,x_3,y_1,y_2)\) and \(F=(F_0,F_1,D_H,Q_H,R)\), using the exact polynomial circuit of 141847bc and \(x_0=y_0=1,\ y_3=4+t\). Work at the split place \((13,i-5)\). The residue data are
\[
 t=0,\qquad z=(12,9,2,6,1)\pmod {13}.
\]
The determinantal profile, graph and scale pivots, and the left-axis pivots used in the previous certificate are units here. The checker independently verifies the five raw equations and their derivatives, with the raw (not monic-normalized) \(R\); the five-square \(z\)-Jacobian determinant is \(8\bmod13\).

Over the henselization of the local base at \((13,t)\), the presentation is the five polynomial equations \(F(z,t)=0\), localized at this residue and at the unit Jacobian. Its residue degree is one. The local étale map therefore identifies the henselized local ring of the selected branch with the henselized local base. In completed coordinates this is also visible directly: \((t,F_0,F_1,D_H,Q_H,R)\) is a change of formal coordinates over \(\mathbb Z_{13}\), since its tangent matrix in the five solved variables is a unit. Setting the last five coordinates equal to zero gives exactly \(\mathbb Z_{13}[[t]]\). Equivalently one can construct the exact \(z(t)\) as the unique fixed point of
\[
 z\ \longmapsto\ z-J_0^{-1}F(z,t),
\]
where \(J_0\) is any constant lift of the invertible residue Jacobian and \(z\) reduces to the specified vector. This contracts in the maximal ideal. These unit and localization conditions certify the branch without trusting a finite list of series coefficients. They give a local factor only, not equations for its global closure at other residue or boundary points.

In particular \(t\) is an étale local parameter, so it gives a nonconstant, generically finite separable projection of the characteristic-zero curve. The proposed plane coordinate
\[
 \ell=x_1+2x_2+3x_3+4y_1+5y_2
\]
has derivative \(7\bmod13\) along the branch, and the finite pure-axis coordinate \(u=-L_0/L_1\) has derivative \(6\bmod13\). Both work as alternative local parameters. This does **not** show that \((t,\ell)\) or \((t,u)\) separates all generic sheets of the global projection.

## What could and could not be reconstructed

The checker first lifts the constant solution to precision \(13^{12}\), then doubles the \(t\)-adic precision with exact truncated Newton steps. It checks **all five raw polynomials** vanish in \((\mathbb Z/13^{12})[t]/(t^{2048})\). The receipt binds every coefficient by digest, along with the initial coefficients and the measured ranks.

For each coordinate, form the coefficient matrix of \(t^i v(t)^j\) through order 2047 and reduce it modulo 13. All the following matrices have 2,048 rows and 1,024 columns, and all have full column rank.

| Coordinates \(v\) | Degree rectangle \((\deg_t,\deg_v)\) searched |
|---|---|
| \(x_1,x_2,x_3,y_1,y_2,\ell,u\) | \((31,31)\) |
| \(\ell,u\) | \((127,7)\) and \((7,127)\) |

These are rigorous **nonexistence bounds in the indicated rectangles** for the characteristic-zero branch, not merely failures of rational interpolation. Any polynomial relation with algebraic coefficients could be made primitive at the split place in a finite extension. Its nonzero residue coefficients would give a linear dependence among the displayed monomials; full rank over \(\mathbb F_{13}\) persists over residue extensions.

No candidate factor was returned in any window. Beyond the tested degrees, verification by order of contact is still too weak with the known curve bounds. For example, for \(\ell\), a bidegree-\((31,31)\) polynomial can have nonzero restriction of order as high as the conservative divisor bound
\[
 31(126656+2\cdot270144)=20675264.
\]
For \(u\) the corresponding bound is 24,079,808. This is not a necessary precision to find all factors, but it explains why even a higher-order modular dependency, if found, would not certify a characteristic-zero relation by the current degree bounds. The missing global data are an elimination factor in \(t\) and a sheet-separating coordinate, with exact algebraic validation, or another certified global triangular presentation for the same germ. The local presentation cannot enumerate the other points of the finite cut on its own.

Alternate right normals over the same left point and bad left pivots have not been touched. No Gröbner job was launched or duplicated for this calculation.

Replay: run the checker with the FLINT Python bindings available and pass the asymmetric-screen option. The computation used python-flint 0.9.0.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_curve_branch.py) · [Receipt](p05_doublet_carrier_rank4_axis_curve_branch-20261202.json).
