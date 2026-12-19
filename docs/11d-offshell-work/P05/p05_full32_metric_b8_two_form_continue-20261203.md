# Exact extremal containment and a bounded two-form continuation

**Result.** One bounded nonextremal batch adds 22 genuine columns without replaying the [33100 pilot](p05_full32_metric_b8_two_form_pilot-20261203.md). The unique nonzero new direction in the post-pilot quotient comes from (33110), left copy 1, right copy 0. The characteristic-zero joined top rank is now at least **40**. The corrected residual remains outside the tested modular span; this is not a characteristic-zero exclusion.

## Why the cheapest extremal types cannot improve the scalar top

Let (R) denote the polynomial-plus-spectator representation in the pinned coefficient frame. Its doubled boost is at most four, since it has four spin slots. Its boost-four Levi module contains precisely the extremal slices of the Lorentz irreducibles of first coordinate two. In each such irreducible of highest weight (h=(2,h_2,ldots,h_5)), that slice is the single (operatorname{Spin}(9)) irrep of highest weight ((h_2,ldots,h_5)). This follows by applying only the compact lowering roots: any word using the noncompact simple lowering root strictly lowers the first coordinate.

The fixed longitudinal two-form (U=e_0wedge e_1) is a compact scalar of boost zero. A genuine two-form intertwiner into a first-coordinate-two exterior copy, restricted to (qotimes U) with (qin R_{+4}), is therefore a compact intertwiner into that exterior extremal slice. Its source (operatorname{Spin}(9)) type can only come from the **same** Lorentz highest weight (h) in (R), since the first coordinate is fixed and the compact tail determines the rest. Every resulting linear map on multiplicity spaces is the restriction of a genuine Lorentz-scalar intertwiner on that matched type. This identifies the top read with a column combination in the complete scalar block, before taking any residue. If the type is absent in (R), the restriction is zero.

Thus all 77 first-coordinate-two two-form pairings are redundant on the fixed top chart in characteristic zero. The 15 first-coordinate-zero or one pairings cannot reach this boost at all. No claim is made about their off-top (q_0) images. This proof uses boost-extremal restriction, not extrapolation from modular ranks. It leaves 61 nonextremal pairs, including the unique pilot pair.

## One batch and the post-pilot quotient

The new batch starts with the cheapest nonextremal (31100) block and includes (31110,31111,32100,32200,33110). It keeps the literal longitudinal tensor, both exterior and right copy IDs, and all 42 coordinates of each result. True Gram factorizations and shared exterior reads retain the full mixed-boost paths prior to the polarization cut. All withheld individual chart entries in the shared traversals match. The parked traceless pairs were not evaluated.

Eliminate quotient row 1 using the pilot read of 32373. In the remaining three quotient coordinates the corrected residual is ((0,54818,23257)). Twenty-one of the new columns vanish there modulo 65521. The (33110) pair ((1,0)) contributes ((0,15657,12443)). Its last two coordinates paired with those of the residual have determinant **7888**, so no residue lift was produced.

The actual joined and augmented chart ranks modulo 65521 are 40 and 41, with unit minors **23832** and **53570**. Diagonal rank is 6 and the diagonal-preserving residue image has dimension 34. The top minor proves a characteristic-zero lower bound only. This leaves 38 nonextremal two-form pairings untested by this batch.

The bounded batch took 14.28 s at 200,474,624 bytes peak RSS, with no cap increase. No other isotype, angular read, or (A_6/Y_5) test was run.

[Receipt](p05_full32_metric_b8_two_form_continue-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_b8_two_form_continue.py).
