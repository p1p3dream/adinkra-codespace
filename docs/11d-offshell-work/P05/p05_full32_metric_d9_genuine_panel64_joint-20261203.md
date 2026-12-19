# Panel 64 through 67: two independent gains, two open rows

The common exact lift now covers **rows 0 through 63 plus rows 65 and 67**, a 66-row selection with unit **48503 modulo 65521**. The contiguous prefix is still 64. Rows 64 and 66 are outside this selected 66-column span, not necessarily the full genuine image.

## Finished carry and residual

The [dual recovery](p05_full32_metric_d9_genuine_panel64_dual_recovery-20261203.md) supplies the missing 31110 tuple ((48378,4156,42811,50193)), preserving all 84 committed cells and reproducing the left-0 control through the same adjoint. The restarted panel uses that tuple without a forward retry. After completing and auditing the grouped direct term, the full 64-pivot witness and target on the four new rows are
[
 (24924,40800,32066,55429),qquad (0,64271,0,606).
]
Their residual is ((40597,23471,33455,10698)) modulo 65521. The four-dimensional residual and each candidate are reduced with respect to the same 64 pivots, leaving the earlier kernel freedom available.

## Independent directions

| Candidate | Quotient on ((64,65,66,67)) |
|:--|:--|
| Scalar 22100 (q_0h_+), copies ((0,0)) | ((0,0,0,13542)) |
| Symmetric-traceless 31110 (q_0h), left 0, raw right 1 | ((0,35672,0,61944)) |

The second direction is from a separate bounded set of untested folded columns. It uses the orthogonal right copy and the cached raw copy-0 response to reconstruct raw copy 1. The new directions fit rows 65 and 67 with residue coefficients ((8209,22411)). The unit, not the residue coefficients, certifies the exact common lift. The complete residual is now ((40597,0,33455,0)). On appending the target, rows 64 and 66 yield the selected-span units 39199 and 40300. These do not give a rank ceiling for the full image.

The literal screen completed 51 of 53 candidates. The added fold screen completed five of 14 candidate IDs; the other nine reached a cap or were parked after their band reached a cap. For example, traceless 31110 (q_0h), left 1/raw right 1, crossed its remaining exterior allowance at 2,484,628 versus 2,484,626, and 31111 (q_0h), left 0/raw right 0, crossed at 11,650,353 versus 11,650,350. Neither response was used. No capped candidate was retried. A further search can retain just the folded coordinates 64 and 66, because both new projected pivots vanish there at this prime.

The literal continuation took 98.32 s with peak RSS 1,093,844,992 bytes, and the added fold screen took 121.76 s with peak RSS 889,765,888 bytes. The old target is unchanged. No source, atlas or top reads were replayed, and no rows past 67 were evaluated.

[Joint audit](p05_full32_metric_d9_genuine_panel64_joint-20261203.json) · [Folded ledger](p05_full32_metric_d9_genuine_panel64_joint-20261203-folded.json) · [Literal panel audit](p05_full32_metric_d9_genuine_panel64_joint-20261203-literal-audit.json) · [Literal ledger](p05_full32_metric_d9_genuine_panel64_joint-20261203-literal.json).
