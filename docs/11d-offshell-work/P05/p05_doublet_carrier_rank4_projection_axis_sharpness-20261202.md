# Rank 149 on the right-axis divisor after one mixed read

The degree-38 detector from 610a6125 has **generic rank 148**, not 149, on (R=0). Its additional cokernel direction is the cubic jet at the pure right axis. A single additional literal mixed-slot minor removes that extra direction: the enlarged matrix has **generic rank 149** on (R), certified by a specific 149-square determinant. The same determinant is a unit on a genuine characteristic-zero H-image curve on (R). That curve has not been identified with the H component through the earlier second witness.

## The extra jet in the original detector

Work at the generic smooth axis root from 87029d66, with (t=y_3/y_0) the right local parameter. The first four cleared rows are the TN rows. Each is divisible by (t); the right-deviation column contributes another (t) in all rows. This gives the previous order-three bound for the selected original minors.

All original row choices use rows 1 through 6. A choice with three or more TN rows already has order at least four. A choice with just two TN rows uses both bottom rows 5 and 6, which read the **same** pinned slot. After factoring one (t) from each TN row and one from the right-deviation column, the leading bottom pair is still proportional. Indeed, at the axis (G_R(y_0,y_1)^{\mathsf T}=0). If (T) has rank three, its adjugate has image in the right-only kernel line ((0,0,y_0,y_1)^{\mathsf T}); if (T) has lower rank its adjugate vanishes. The two pinned entries in this one slot are consequently all multiples of ((y_0,y_1)^{\mathsf T}). Dividing the right deviation first merely replaces its input column by a regular one before applying the same adjugate. Thus the order-three coefficient of these minors is zero as well.

The old degree slice therefore annihilates all four jets (1,t,t^2,t^3). They are independent: use (y_0^{38-j}y_3^j) for (j=0,1,2,3). This proves rank at most 148 and shows the earlier common-factor power-three lower bound can be strengthened to power four for the original matrix. There is no claim that its maximal minors have valuation exactly four.

## The single mixed-slot repair and unit specialization

Use cofactor rows ((1,1)), right amplitude column 3, and cleared matrix rows ((1,2,5,7)). Rows 5 and 7 are from distinct pinned slots. Take this minor times (y_0) to reach degree 38. It is still a necessary detector: the same four scales annihilate all twelve rows on an actual regular lift. Its order at the pure-axis root is at least three, by the two TN factors and the right deviation. There is no common proportionality requirement across the two pinned slots.

At the split prime (13) with (i=5), use the archived H left residue (x=(1,12,9,2)). Here (R=0), its gradient is ((7,9,9)), and the left profile pivots are (9,11). The unique pure right root is ((1,2,0,0)). The right profile Jacobian in ((y_1,y_2)) has determinant (11). Its right jet through order three is
[
 y_1=2+5t+8t^2+3t^3,qquad y_2=10t+12t^2,qquad y_3=t
 pmod {t^4}.
]
The checker verifies the four-jet map kills the entire old coefficient matrix, finds 148 independent old columns, and evaluates the mixed column as ((0,0,0,6)^{\mathsf T}) in those jet coordinates. The receipt records all 149 column labels and 149 rows of the enlarged determinant; its residue is **5**. This one exact specialization on (R) proves nonvanishing modulo the characteristic-zero (R): the profile denominator has good reduction, and the degree-eight resultant retains a unit leading coefficient. If the localized determinant vanished over the generic point of (R), its numerator would be divisible by (R) and could not have this nonzero residue. The original rank is therefore exactly 148 generically, and the enlarged rank exactly 149 generically. The enlarged rank is at most 149 by its three-jet obstruction.

At good pivots, any additional regular right root, including one at right infinity, would supply an independent evaluation beyond the three axis jets. A cube of a nonzero middle coordinate times a suitable linear power separates it from the jet. Such a root therefore requires **rank at most 148 in the enlarged detector**.

## A genuine H-image curve is not contained in that rank deficit

The *other* right normal at this archived residue, (y=(1,6,1,4)), is not the pure axis. The two response pivots are (4,10), the joined graph determinant is (10), and the common-TN scale pivot is (5). The projective line ((1,11,11,1)) has equal nonzero products. Its normalization uses a square root of (6), available over the unramified quadratic extension if needed. Both physical slot ranks are two, and the pair is off the normal diagonal.

At this regular H point the five equations
[
 F_0, F_1, det S, s_Lt_L-s_Rt_R, R
]
have Jacobian rank five in the six affine normal coordinates; the minor with (y_3) omitted is (2mod 13). Here the scale line is recovered by the indicated three-square pivot, exactly as in the archived H construction. Fix (y_3=4) for a square Hensel system. All pivots are units, so this specifies a smooth algebraic characteristic-zero point of a one-dimensional H-and-(R) germ. Algebraicity follows from the invertible Jacobian of the sliced five equations over (mathbb Q(i)). The right derivative of the four H equations has a unit three-minor (determinant 11), so the left projection has zero-dimensional fibre locally and the image of this germ is a curve. The 149-minor is a unit there. On a dense open of that actual H-image curve, no projective right root of the full pinned problem can be regular, irrespective of which right normal maps to that left point.

This establishes an actual curve test, not only generic rank on the ambient divisor. The H-image curve just certified comes from archived rational H indices ((2134,1024)). Its global component relation to the earlier dce315a1 second H witness is not known. No assertion is made about that earlier component's intersection with (R), any other rank-defect curves, exceptional positive-dimensional left fibres, or left pivot/infinity boundaries. No divided maximal minor, transverse equation, or metric fit was used.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_projection_axis_sharpness.py) · [Receipt](p05_doublet_carrier_rank4_projection_axis_sharpness-20261202.json).
