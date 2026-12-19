# U1234-R5-L1: literal input and exact solver profile

Use normals \((1,x_1,x_2,x_3)\) and \((1,y_1,y_2,y_3)\). The selected units are the two first profile cofactors, the two first deviation components, the joined graph determinant, the determinant of the first-four H-TN block \(U\), the right projected entry in literal row 5, the first left amplitude coordinate, and \(\rho,\omega\). Neither normal is fixed to a slice. The normalized amplitude directions are literal, with the shared reciprocal product \(\rho\omega\).

The input imposes rank one of the **projected correction** using the row-5 right unit and the correction proportionality equations. It then imposes actual amplitude compatibility. It does not impose a rank on the binary quadratic coefficient matrix. The both-amplitude-zero fibre is not part of this selected unit chart.

Run the exact saturated profile plus 7+3 input from this directory:

```sh
Singular -q rank1-U1234-R5-L1-pretarget-slimgb.sing
Singular -q rank1-U1234-R5-L1-pretarget-sba.sing
```

The two inputs contain identical equations over Q(i), with identical quadratic auxiliary and inverse-variable equations. Only the final basis routine differs. The augmented input is retained separately for reproduction of the earlier stronger probe; it is not a pretarget result.

## Identified execution blockers

- **slimgb:** the last complete emitted marker is `3M[100,bbbbbbbbbbbbbbbbbbbbbbbb100](70085)` in degree-three critical-pair processing. The live process did not return a basis. A one-second stack sample at 10 ms intervals found 84 of 86 samples under GMP integer multiplication from Singular's coefficient arithmetic, including large-integer FFT multiplication. This is exact coefficient growth, not a parser failure. The sample reported a 3.5G peak physical footprint.
- **sba:** same literal input, signature-based solver. A one-second sample found 44 of 86 stacks in `syzCriterionInc`, with additional leading-term, pair insertion, and work-list operations. It was stopped after checking that it had returned no basis, at 58.29 seconds wall time, 58.11 seconds total CPU time, and 13,320,070,840 bytes peak physical footprint. This run hit a pair-management and memory-growth limit, not a mathematical exclusion.

There is no saturated dimension, unit certificate or survivor for the actual chart. No witness, boundary, or binary test was replayed for this receipt.

[Exact slimgb input](rank1-U1234-R5-L1-pretarget-slimgb.sing) · [Exact sba input](rank1-U1234-R5-L1-pretarget-sba.sing) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_solver_profile-20261202.json).
