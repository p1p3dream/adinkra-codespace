# One genuine two-form (B_8) column on the frontier quotient

**Result.** The single ((3,3,1,0,0)) two-form pair raises the joined characteristic-zero rank lower bound from **38 to 39**. Its quotient read is ((0,32373,14339,45249)) modulo 65521. The corrected residual still does not lie in the resulting modular span. This is one genuine two-form column, not an estimate of the full two-form image, and it leaves the parked traceless pairs untouched.

## Defining map and holdout

Tensor the literal (Lambda^2 V) on the polynomial-plus-spectator side of
[
 operatorname{Hom}_{operatorname{Spin}(11)}
 ig((Lambda^8 S)^*,Gamma_3otimes SotimesLambda^2 Vig).
]
The compact boost-zero polarization is the longitudinal plane (e_0wedge e_1). The bivector map sends (awedge b) to ([Gamma(a),Gamma(b)]/2); the chosen raw polarization maps to (Gamma_0Gamma_1), with the literal unit normalization in the receipt. The 55 increasing raw Clifford pairs have Frobenius Gram (32I). All 550 pair actions for the ten signed simple-root moves agree with the literal spin commutator. Exterior orientation, not symmetric sorting, is used in vector slots. Only the eleven degree-three pure-spinor trace equations are imposed; there is no extra vector trace.

The exact common-weight inventory has 153 pairs, grouped by first coordinate (0,1,2,3) as (1,14,77,61). The global (q_0) width 105 is not used as a top rank. For ((3,3,1,0,0)) there is one left copy and one right copy. The highest slice sizes are 72 and 28, with ranks 71 and 27 and unit pivot determinants 65441 and 4. The right calculation therefore uses the actual global highest pair, the full boost-lowering path, and the original norm before reducing to the invariant longitudinal polarization. The computation uses the same contravariant and exterior-covector transports as the existing chart.

For a raw holdout outside every quotient covector support, chart row 7 is **47254** both with signed transverse transport and with a separate literal untransported right and left read. The holdout uses ten raw weight packets. It is a component check, not another column. Pilot plus holdout took 5.69 s and 171,573,248 bytes peak RSS, within the existing work caps.

## Quotient and rank certificate

The four supplied quotient rows were verified to annihilate the entire previous joined chart. For the new column (c) and corrected residual (r), their reads are
[
  Qc=(0,32373,14339,45249),qquad Qr=(0,31859,11919,41278).
]
Rows 1 and 2 in zero-based quotient coordinates give determinant 52350 on ([Qcmid Qr]). The actual full-chart top and augmented minors have residues 8462 and 43102 and sizes 39 and 40. The diagonal residue rank remains 6, so the enlarged residue diagonal-preserving image has dimension 33. The unit top minor proves the rank lower bound in characteristic zero. The augmented residue minor is not an exclusion in characteristic zero.

[Receipt](p05_full32_metric_b8_two_form_pilot-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_b8_two_form_pilot.py) · [Input quotient](p05_full32_metric_b8_frontier_quotient-20261203.json).
