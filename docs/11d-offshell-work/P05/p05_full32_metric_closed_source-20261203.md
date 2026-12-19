# The missing spinor-gauge path in the finite metric source

The source definition is the archived finite comparison \(\Phi=\epsilon\sum_n(-hV)^n i\). At zero momentum \(V=D_0\), \(d(0)=0\), and \(h=\theta\partial_\lambda/N\) at the degree of the incoming term. The metric antifield input is the raw transverse Euler tensor \(y=4\sum_{j=2}^{10}e_{jj}\), reproduced from the archived Euler array on \((e_0+e_1)^2\) at the unrescaled momentum \((1,-1,0,\ldots)\). The ordinary pinned gauge transpose also kills \(y\), by transverse support. The physical metric factor used in the earlier comparisons is \(-1/16\) on this raw input.

## Two paths, with no coefficient fit

The first two arrows from bosonic \(F_6\) are the coefficient dual \(BF^T\) and \(J\). At fermionic \(F_4\), the defining map branches:
[
  \begin{array}{ll}
  F_{3B}:& BF^T,\ J,\ BF,\ HB,\ H_2,\ H_3,\\
  F_{3E}:& BF^T,\ J,\ HF,\ Q_g,\ H_2,\ H_3 .
  \end{array}
]
The old cofactor contains only the first line. The second uses the literal fermionic homotopy and the spinor-ghost gauge map, with rows \(C\Gamma_r\) and \(-C\Gamma_{rs}\) in the archived lower-index convention. The \(BF^T\) starts on the ordinary coefficient dual, not an untransported field copy.

Both paths use symmetric quadratic coefficients (weight two off diagonal in the polynomial). Polarizing gives twice the symmetric bilinear tensor, once per quadratic step. The signed polarized factors on the raw blocks are \(1,-1/54,-1,-1/216,-1/2160,-1/23760\) for the first path and \(1,-1/54,-1/54,1,-1/2160,-1/23760\) for the second. The successive homotopy denominators are \((1,3,4,6,8,10)\) and \((1,3,5,6,8,10)\). The super sign is \((-1)^{21}\) for both. Consequently, with raw alternating cofactors \(F_B,F_E\),
[
 \Phi_0(y)=\frac{F_B-(16/5)F_E}{3448023220224000}.
]
These are ordinary polynomial coefficients. The extra factorial in a Fischer contraction is a dual readout convention, not an extra weight on this chain map.

## Literal replay and chart

At \(a=e_{16}+i e_{18}\), the truncated \(D_3D_4\) has 144 nonzero entries modulo 65521; the bosonic entry \((12,269)\) is \(1\), and the missing spinor-gauge entry is \(-1\). The full products on the pinned two-path circuit vanish. All six stage equations \(\iota_a I_m+(-1)^{m-1}D_0(a)I_{m-1}=0\) pass on the subwords of the failing five-radical word. The first old left versus full right mismatch is at stage 3, word \((1,4)\), spinor-ghost row 21, residue 21839. The omitted branch is thus detected before the final scalar augmentation.

The old theta16 and theta18 coefficients for the failing word were 24069 and 32374. Adding the derived second path changes them to 10826 and 38028 in the old raw numerator scale. Their active contraction is zero. The previously used five-radical witness on \((1,2,4,7,14,31)\) changes from 25044 to 55714 and remains nonzero.

All 680,634,240 literal integer arrow intertwining cells passed for the eight generating compact rotations, using the coefficient-dual generators on antifield slots and the polarized symmetric-charge variance. The corrected cochain was evaluated on all 11,176 adapted fibre coordinates; it satisfies all 103,192 stabilizer and closure equations, including the 316 literal active-contraction rows. Its 42 coordinates agree with independent Majorana row evaluations through the sealed chart matrix. All seven diagonal differences vanish.

On the old off-diagonal row, \(v=e_{16}\), word \((1,2,3,4,7,14,31)\), the restored target, candidate, and residual are **29783, 59320, 35984** in the old raw numerator scale. The residual is **63272** after the archived metric factor, or **20442** after also applying the finite comparison denominator, modulo 65521. The old 600 does not transport unchanged.

The bounded full fibre read took 176.82 s and at most 1,853,652,992 bytes RSS; it enumerated 3,870,871,446 exact sparse multiply-adds, below the existing 5-billion read guard. It reused the previously completed integer equivariance check; it did not rerun any angular coefficient.

## Scope of the repair

The ten angular coefficients and their accumulated value 62256 apply to the historical bosonic-only cofactor residual, not to the restored closed metric source. Their computations were not replayed. The earlier raw single-word Euler and trace comparisons, old diagonal/off-diagonal normalization, and the primal top-minor evaluations use this same incomplete circuit; numerical conclusions from those reads require the full map. The old five-radical single witness survives as stated above; a wider rank certificate is not recomputed here. The character counts, actual 42-row target chart, abstract diagonal identity for genuinely closed \(F\), and geometric weight restrictions are independent of this missing path. The chart test supplies a corrected source, not membership in the restricted \(B_8\) or coupled \(A_6/Y_5\) image.

[Literal stages and provenance](p05_full32_metric_closed_source-20261203.json)
