# Pure-spinor seed coverage audit

The metric-only theta-five follow-up correctly rejected its first run:
726 rows were evaluated, but every right side and both shape images vanished.
It did not validate the printed formula. The earlier 640 nonzero channels
were entirely in the three-form sector.

An exact GPU scan of all seeds lambda=e_0+i e_b, with i^2=-1 modulo 65521,
found 15 solutions to the eleven quadrics. The old b=1 seed has zero
rank-two bilinears and Jacobian rank 6. The b=2 seed has four nonzero
rank-two bilinears and Jacobian rank 9. The scan exports every seed result;
it does not claim these sparse seeds exhaust the pure-spinor variety.
A Spin rotation alone would not fix a rank-stratum problem.

The first-momentum circuit is unchanged. Version 4 selects a pure seed with
nonzero rank-two bilinears and requires separate nonzero metric and three-form
coverage. At b=2, all 2541 field/momentum channels pass their selected closure
check, with 707 nonzero metric and 1036 nonzero three-form right sides.
There are 1743 nonzero right sides in total, 798 zero-right-side channels,
15932 valid coefficient queries, and [4086,4315,1699] nonzero path entries.
The end-to-end raw-coefficient mutation control is detected on 2531 rows.

All four modes pass. Normal execution took 0.375440s and replay 0.359041s.
Payload SHA256:
dcec203c8152e0418f539a9e8b981596cfeffdf4957e60124533c7f879bdad01.
The old point tests remain bounded diagnostics, not generic/global statements.
The sealed rational leading gravitino identity is unaffected: its completeness
and rational certificate use unconstrained polynomial coefficients, not a
special pure-spinor-point evaluation.
