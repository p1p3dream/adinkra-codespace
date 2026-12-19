# The full left-normal rank test shares a persistent right-axis divisor

**Result.** Every maximal minor of the degree-38 left-normal matrix in receipt 610a6125 has the same explicit degree-eight divisor to at least the third power, even after removing the left profile pivots. This is forced by a three-jet at a pure right normal. The divisor meets the projective left image of the known H component in a nonempty curve. The curve is a feature of the elimination, not evidence for a regular right lift. Its intersection with the affine left pivot open of that particular component, and any other residual curves, are not yet classified.

## Compute the right-axis divisor

On (x_0=1) restrict the two literal profiles to (y=[v:u:0:0]), and dehomogenize by (v=1). Write the resulting binary quadratics as (F_0=a u^2+b u+c) and (F_1=d u^2+e u+f). Put
[
 L_1=ae-db,qquad L_0=af-dc,qquad
 R=L_0^2-L_1(bf-ec).
]
This is their homogeneous Sylvester resultant, so it detects their common axis roots without ignoring (v=0). The circuit builds it over (mathbb Q(i)) directly from the two four-square profile determinants.

At the split prime 13 with (i=5), (R) retains degree eight and factors as one irreducible degree-eight polynomial. Degree preservation and primitive reduction prove irreducibility over (mathbb Q(i)). No geometric irreducibility claim is needed. The receipt also verifies the following statements by polynomial identities and nonzero remainders, not by sampling fixed left normals:

* (a) and (L_1) are nonzero of degrees two and four. At the generic point of (R) the unique axis root is (u=-L_0/L_1) in (v=1). The root is not at infinity there.
* Both factors of the old profile pivot product (Delta) are coprime to (R). The degree-four factor is nonzero and the degree-eight factor has nonzero remainder modulo (R). In particular the new divisor is not explained by clearing a left pivot.
* Substituting the axis root into the two-profile Jacobian in ((y_1,y_2)) gives a nonzero determinant. The numerator has degree twelve and nonzero remainder modulo (R). Thus, over the generic residue field of (R), the projective right profile curve is smooth at this point and (y_3/y_0) is a local parameter.

Nonzero remainders in the split reduction lift here because the leading coefficient of (R) is a unit and its degree is retained. These are coefficient tests for characteristic-zero statements.

## Why every choice of maximal minor shares it

Let (I=(y_2,y_3)) at the generic right axis point in (y_0=1). The right graph columns obey (G_R(y_0,y_1)^{mathsf T}=0) modulo (I) by the two literal profiles. In particular (G_R) has rank at most one on that axis. Every cofactor in the first two rows of (operatorname{adj} T) uses both right graph columns and hence is zero modulo (I). The same is true of (det T). Therefore the four TN rows of the cleared twelve-row table are in (I) for every scale column. Moreover the raw right-deviation column is in (I) in all rows, and in (I^2) in the TN rows.

Each four-square detector uses at least two TN rows. Each determinant term thus has at least three powers of (I): one per TN row and one for the right-deviation column. In the six row choices the bounds are (5,4,4,4,4,3). This argument does not distinguish one chosen cofactor or one chosen amplitude column. It also does not select a scale line or assume anything about its product.

On the smooth right profile curve, (I) is the maximal ideal of the axis point. Degree 38 separates its length-three jet, since (y_0^{38},y_3y_0^{37},y_3^2y_0^{36}) restrict to (1,t,t^2) in the local ring modulo (t^3). Each column of the full (152	imes1752) matrix annihilates these three tests. Thus its rank at the generic point of (R) is at most 149. Localize the left parameter ring at (R); it is a DVR, and (Delta) is a unit there. Smith invariants or ordinary elimination over this DVR then give valuation at least three for **every** maximal minor. Selecting other columns from the same matrix cannot remove this divisor.

### Separate the axis artifact from further right support

At the generic left point of (R), the degree-38 part of the right profile quotient modulo (I^3) is exactly this three-jet. To see that no finite-degree artifact remains, translate (y_1) to (z=y_1-u y_0). Modulo (I), the two independent binary profiles span (y_0z,z^2). Hence (z^2in I) and (z^6=0) modulo (I^3). The truncated polynomial ring before imposing the profiles is free over the remaining coordinate (y_0), with basis (z^a y_2^b y_3^c), (0le ale5, b+cle2). The two quadratics give module relations generated in degrees at most nine. The degree slices consequently stabilize by degree nine and agree with their dehomogenized value: length three by the unique smooth axis point. It follows that the degree-38 image of (I^3) has dimension 149.

Any additional regular right root would give another independent evaluation: choose a nonzero middle coordinate at it and cube that coordinate, then multiply by a linear form nonvanishing there to reach degree 38. This section vanishes on the axis jet but not at the extra root, even if it is at right infinity. Thus on this generic axis chart the residual test for a regular lift is **rank at most 148**, not rank below 152. No rank-149 equality is asserted. In particular, simply dividing the old determinants by (R^3) does not by itself test all points on (R).

## What this says about the witnessed component

The ambient right-coordinate Jacobian of the four H equations at the archived second witness has a unit three-square, determinant (4mod13). Together with the archived smoothness certificate on the two-dimensional H locus, this proves the differential of its left projection is injective there. The component has a two-dimensional projective left image and a generically zero-dimensional projection fibre.

At the same archived witness, (R=10mod13), so (R) does not contain that image. The degree-eight homogenization of (R) is a genuine positive-degree divisor and its intersection with the projective left surface is a nonempty curve. This establishes a common curve source on the **projective closure**, independently of transversality or the metric. It does not prove how much of that curve lies in (x_0Delta
e0). The parts on (x_0Delta=0), possible exceptional positive-dimensional projection fibres, and the rank-148 residual locus must be kept separate. No physical solution is obtained by taking the pure-axis profile root; its right middle pair is zero and its right graph has lost rank.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_projection_axis_divisor.py) · [Receipt](p05_doublet_carrier_rank4_projection_axis_divisor-20261202.json).
