# Actual field quotient: a 124-dimensional certificate independent of the mixed compiler

On the pinned trait, in the compact-scalar, active-Morita, grade-five plus contraction kernel, at least **124 of 140 field directions are independent modulo genuine incoming gauge**. This is a result about a particular corner, not 124 wave states, a simple representation, a rank ceiling, or a wave-bearing stage.

The exact character of the full generic raw field domain before gauge is 140: 34, 70 and 36 ordered seeds at radical polynomial degrees r=0,1,2. This includes 17 low-count seeds that were absent from the earlier regular frame. Their coefficients were constructed from the contraction on exact global ideal banks. The literal ordered seeds for all 140 columns are in the bundle. Each is stored as an integer numerator and positive denominator. Non-self pairs use the plus sum; the self case (9,1) uses the already normalized plus seed once.

## Certified quotient rank lower bound

Filter fields and equations by minimum radical polynomial degree r. In the graph of a seed the correction raises r by two; volume reflection preserves r. The physical differential's radical terms raise r by one and its active terms preserve r. Thus the same-degree diagonal block of the actual D on a seed is the active differential of the reflected seed, and every block with output degree less than the input degree is zero. This triangularity refers to the seed frame and coordinate grading, not a decomposition into invariant physical sectors.

In each diagonal block we selected and reconstructed an actual square minor. The independent verifier reads the ordered raw numerators, applies the signed volume pullback where required, and evaluates the transpose of the two active creation operators at the pinned point. It checks all selected entries as integers, then takes each determinant modulo 65521.

| Input degree | Seeds | Minor size | Determinant modulo 65521 |
|---:|---:|---:|---:|
| 0 | 34 | 24 | 24347 |
| 1 | 70 | 64 | 31919 |
| 2 | 36 | 36 | 15266 |

Block triangularity gives a literal 124-minor with determinant **50589 mod 65521** in the stated, column-scaled ordering. Nonzero evaluation at delta=1 proves a nonzero generic minor. As D kills each genuine incoming gauge, those 124 field classes are independent after taking the genuine quotient. No assumption that all closed fields are gauge is needed for this lower bound. A separate direct forward calculation on all 36 r=2 columns checked the reflected field, the opposite equation parity, D squared zero, and rank 36 on the full evaluated differential.

## Null fibre and action controls, separate from the rank bound

At null count three in the indicated ideal field space, there are 20 raw field directions and six genuine incoming gauge directions. These six span exactly the intersection with the ambient gauge image in this calculation. The bundle supplies 14 actual representatives of the quotient and an exact checking script. An independently bound active-corner wave functional evaluates to one on the selected ordinary wave and kills every ambient incoming gauge column. Neither this count-three dimension nor the wave dimension is to be added to 124.

For the eventual identification step the shifted quartic central *character* distinguishes the 124 candidate diagram orbits of the archived generic spectrum. The included raw-polynomial controls check equivariance of D on one actual plus field for four generators. Neither the character check nor this ambient action control computes the wave's irreducible label. A simple generic stage must be matched to the **integral** field/equation lattices; its null jump then identifies the carrier. Do not reuse the [withdrawn Casimir panel](p05_full32_cartan_mixed_order_correction-20261205.md) for that step.

[Data, source generators and verifier](p05_full32_cartan_direct_field_frame-20261205.tar.gz), SHA-256 `7fa4e154f933420f69f8bcb1ad9f750cf3c9535c65e557140858c29aeb697f95`. To independently verify the 124-minor, extract and run `python3 verify-leading.py` from the extracted directory. That verifier requires only Python's standard library.
