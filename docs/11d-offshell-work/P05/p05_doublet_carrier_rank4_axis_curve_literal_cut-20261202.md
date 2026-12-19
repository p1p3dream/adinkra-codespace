# Direct pinned-profile cut on the identified H-axis curve

The literal equations for a lift on the H-and-\(R\) curve through archive point \([2134,1024]\) give a **zero-dimensional necessary cut on that identified component**, with length at most **10,992,576**. This replaces the degree-11,162 projection determinant for this particular own-right test. It does **not** replace that detector for alternate right roots over the same left normal. The full literal finite algebra has not been enumerated.

## A small exact cut on the identified component

Take the first three rows of the cleared H scale matrix \(S^\#\). They are the selected scale pivot. Append **literal pinned-profile row 5** from the twelve-row matrix. Call the resulting four-square determinant \(D_{\rm pin}\). On the pivot open the three H rows determine the projective scale vector \(w\), so \(D_{\rm pin}=0\) is precisely that one pinned homogeneous equation on \(w\). Using one pin is enough to get a necessary enclosure; the seven remaining pins can only shrink it. This uses neither an expanded \(N(x)\) nor any quotient of an old projection determinant.

The checker folds the literal data at the exact algebraic point's split residue and returns the eight augmented determinants for rows 5 through 12:
\[
 (11,8,12,4,4,9,10,4)\pmod {13}.
\]
The raw selected scale pivot is \(10\bmod13\). The selected \(D_{\rm pin}\) is therefore a unit at the lifted algebraic point. The three H rows each have only the scale-column weights; pinned row 5 carries one extra left-normal factor, so \(D_{\rm pin}\) has bidegree \((42,21)\). The certified curve \(C\) is the unique local component of the five projective equations from 141847bc at that lifted point. The exact finite necessary ideal on \(C\) is
\[
 I(C)+(D_{\rm pin}).
\]
The closure of this cut is zero-dimensional, since \(D_{\rm pin}\) is not identically zero on \(C\). Its length on the normalization is at most
\[
 42\cdot126656+21\cdot270144=10992576,
\]
using the earlier separate projection-degree upper bounds. This is a support bound, not a length computed by a Gröbner basis. The exact cut emitter gives the literal five-equation enclosure and sixth polynomial over \(\mathbb Q(i)\); treating the whole six-equation ideal as finite would require additional component control.

## Sparse presentation for actual computation

Use affine \(x_0=y_0=1\) and the finite pure-axis root \([1:u:0:0]\). Replace the degree-eight resultant by its two literal profile equations at that root. Keep six response variables, with fourth entries set to 1. Impose all eight bilinear response equations. Normalize \(t_R=1\), retain \(s_L,s_R,t_L\), and impose \(s_R=s_Lt_L\). For the two middle directions introduce \(b_i\) and impose \(b_i n_{i,3}+n_{i,2}=0\), so \(z_i=(1,b_i)\).

Let \(U\) be the two-by-eight physical outer table for the pinned rows, and \([Q_L,Q_R]=U J^{-1}\). Keep the sixteen equations
\[
 G_LQ_L+G_RQ_R=Y_R-Y_L .
\]
The four common-TN rows require \(G_LQ_L+Y_L\) to annihilate the right kernel of the literal TN join. For each physical slot the two pinned equations per row are the product of the linear physical row in \(U\) with the two literal normal columns. Altogether this enforces all eight pins. The chart inverts \(\det T,x_3y_3,t_L,s_L\). Thus the scale is nonzero, the graph solve is the literal one, and no transverse-target or metric assumptions are added.

There are two equivalent layouts when the two chosen slot-normal minors are units. The polynomial-null-frame layout clears the two-by-two slot pivots and has 30 variables, 37 generators, and 8,181 characteristic-zero terms. The smaller **linear-pin layout** keeps the eight additional leading-slot coordinates and imposes the eight bilinear pins directly. It has 38 variables and 45 generators, maximum total degree five, 1,861 terms over \(\mathbb Q(i)\) and 1,735 terms at the split prime 13. Both are executable local inputs.

The solver ideal is an **enclosure**, not \(I(C)\). It retains other H-and-\(R\) components, additional response/scale fibres where the selected rank-three pivots fail, and finite pure-axis roots outside the good axis pivot. It does not tag a geometric component using the Hensel point. The local chart and its witness suffice for the support bound above, but enumerating only that component from an unsplit solver output requires the saturated component prime or an equivalent factor-selection certificate. Left infinity, left profile/axis-pivot drops, and alternate right lifts are kept separate.

## Measured elimination blocker

The linear-pin inputs assembled successfully in both exact and split arithmetic. Local slimgb probes reached critical-pair reduction, not a basis. The split-prime trace entered a 9,731-row batch with 162,165 irreducible and 111,630 reducible monomial columns, without returning a rank or dimension at that stage. The exact input passed the small degree-two and degree-three batches, then continued processing degree-four batches without a basis. This is a solver blocker, not evidence of a nonempty or empty finite fibre. No old full-chart job was changed or restarted.

[Exact direct cut and emitter](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_curve_literal_cut.py) · [Direct cut receipt](p05_doublet_carrier_rank4_axis_curve_literal_cut-20261202.json) · [Sparse input generator](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_curve_literal_pins.py) · [Characteristic-zero sparse input](p05-axis-curve-literal-pins-qi.sing) · [Split-prime diagnostic input](p05-axis-curve-literal-pins-f13.sing).
