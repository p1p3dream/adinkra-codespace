# P05: Reciprocal outer containment and the two signed TN directions

Scope: full visible rank four, fixed c=0, original graph ranks (1,1), augmented ranks (3,3), aligned nonzero common middle, and response ranks (2,2) on the two-dimensional outer projection E. On the reciprocal part let R0,R1 be the outer probe rows obtained from the two physical slot lines on the first side. The other side exchanges them. Assume they span a two-plane R, as required by the response ranks.

## Pure-middle outer containment is consistent

A pure-middle transverse row can be tested by substituting away its invisible coefficients. On each side its middle probes must belong to the graph-normalized affine line supplied by the graph-plus-middle projection of E. After substitution, compare first-left with last-right and last-left with first-right, modulo R in the outer probes. The literal TN terms cancel in this paired comparison.

The resulting eight-row system has two scalar unknowns. All 2-minors of the coefficient-plus-target matrix vanish identically. The coefficient columns have the same zero locus as the graph-plus-middle residuals of E, and the augmented column vanishes on that same locus, with the axis and infinity patches included. Therefore the paired system is consistent even where its rank drops. The joint map from TN to the two outer channel quotients modulo R is surjective: the two-square minors of the projected annihilator give the unit ideal on every projective patch. Thus one common TN lift realizes the paired constraints.

This is an existence result for **outer containment on the pure-middle row**, not a full six-probe lift. In particular, equality of the actual outer-channel middle readouts with the prescribed transfer is not implied.

## A non-pure reciprocal slice requires a signed TN direction

For the two projected source rows in E, the fixed paired outer differences vanish modulo R without changing coefficients. A non-pure graph-zero slice has a nonzero middle-probe projection. Its transfer from R to the middle probes vanishes on the shared TN outer line h and is otherwise a nonzero scalar times a fixed middle direction.

Write h = a R0 + b R1. In the basis R0,R1 a linear form killing h has coefficients proportional to (-b,a). Since the partner interchanges the two rows, the two necessary paired differences on E have the form -b X+a Y=0 and a X-b Y=0, where X,Y are the scalar-weighted nonzero quotient columns from the two sides. The exact coefficient-zero-locus check excludes X=0 or Y=0 on the non-pure branch. Therefore a^2=b^2: h must be R0+R1 or R0-R1. This is a restriction from the paired lift, not from a numerical scan of the TN conic.

At the singular aligned graph quartic there is no reciprocal pure profile, as certified by the homogeneous profile resultant 361 mod 1049. The two signed TN quadratics have nonzero leading and constant coefficients and nonzero discriminants. This leaves at most four reciprocal projected slot pairs per singular graph root, before the remaining lift equations.

## The non-reciprocal obstruction loses a second reversal factor

On the generic reciprocal divisor, the 18-variable transverse coefficient matrix has two independent TN shifts, and the preceding existence result makes its affine right-hand side consistent. Its augmented rank is therefore at most 16. The 18-square augmented minor used in the [non-reciprocal certificate](p05_doublet_carrier_rank4_aligned_slot_split_singular_finite-20261202.md) vanishes to order at least two on the reversal divisor, by row reduction over the residue field at that divisor. After division by both reversal factors, the lift form has bidegree (4,4). The divided resultant is nonzero, with residue 231 at the same good prime and first slot [1:1].

The first-slot resultant degree is now 16. The [two invalid kernel-containing pairs](p05_doublet_carrier_rank4_aligned_slot_split_singular_axes_no-20261202.md) still consume at least four each, since the reversal factor is a unit at both. This gives at most eight non-reciprocal projected pairs per singular graph root. Both bounds are for projected pairs, not successful lifts, metrics, or core solutions.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_reversal_probe.py) · [Signed forms and projective receipt](p05_doublet_carrier_rank4_aligned_reversal_probe-20261202.json).
