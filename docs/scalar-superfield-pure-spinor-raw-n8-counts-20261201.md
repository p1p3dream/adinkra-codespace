# Raw \(N=8\) pure-spinor diagnostic: exact dimensions and assembly bottleneck

1 December 2026. Continuation of the [two-input diagnostic](scalar-superfield-pure-spinor-raw-n8-diagnostic-20261201.md). This counts the fixed-weight covariant slots and the invariant panels. It does not test span membership.

## Complete character dimensions

Let \(X_m\) be the harmonic \(m\omega_1\) multiplicity in \(P_3\otimes\Lambda^{13-2m}\Sigma_D\). In doubled orthogonal coordinates the spinor weights are the \(32\) sign tuples; the Weyl group is the signed permutation group. The count extracts the coefficient at \(\lambda+\rho\) after multiplying by the Weyl alternant \(A_\rho\). It uses \(P_3=\operatorname{Sym}^3\Sigma_D^\vee-(V\otimes\Sigma_D^\vee)\) as a character: the archived [degree-three sequence](adynkra-11d-first-momentum-metric-inventory-proof-20260913.md) has no linear relation among the vector quadrics. The signed calculation separately counts the ambient and ideal slots and agrees with the subtraction. The archived spinor-32 and vector-spinor-320 leading target multiplicities are recovered as controls.

| \(m\) | \(r\) | Ambient multiplicity | Ideal multiplicity | \(\dim X_m\) | Raw transverse weight-zero coefficients in \(Z_m\) | \(\operatorname{Spin}(9)\) invariant \(Z_m\) | Null-rotation vector-multiplicity panel |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 13 | 5 | 1 | 4 | 1,294,750,720 | 1,212 | 4,557 |
| 1 | 11 | 11 | 3 | 8 | 455,986,288 | 707 | 2,084 |
| 2 | 9 | 18 | 5 | 13 | 68,032,368 | 253 | 512 |
| 3 | 7 | 15 | 4 | 11 | 3,370,160 | 41 | 40 |
| 4 | 5 | 2 | 0 | 2 | 24,080 | 2 | 0 |

Thus the actual global evaluation space has dimension **38**, assuming the earlier evaluation/highest-weight identification. A direct transverse-kernel assembly for the first slot would have 1,212 invariant inputs and up to 4,557 vector multiplicity rows, with expected rank 1,208. The weight-zero coefficient counts agree between the \(B_5\) character and the split \(B_4\) character. They count entries before obtaining invariant tensors, not dimensions of the final comparison.

The reduced target panels use compensated \(\operatorname{Spin}(9)\) singlets in the parity-\(g\bmod2\) active Morita factor. The columns below separate raw radical-dual \(\lambda\) counts \(b\); \(N=13+b\) throughout. For \(P_4\) the character includes the first degree-four syzygies \(11+55\) of the archived resolution.

| Pure-spinor degree \(g\) | Dimensions by \(b\) | Total | Outgoing differential rank from reference cohomology |
|---:|---|---:|---:|
| 0 | \(1\) | 1 | 1 |
| 1 | \(3,2\) | 5 | 4 |
| 2 | \(6,8,2\) | 16 | 12 |
| 3 | \(8,12,5,1\) | 26 | 13 |
| 4 | \(7,11,6,0\) | 24 | not needed |

The ranks use exactness of the ordinary gauge tower below the fields and the one physical Morita class at degree three, transported by the archived finite comparison. In particular \(\operatorname{rank} d_2=12\) and \(\dim(Y_3^{\rm inv}/\operatorname{im}d_2)=14\). This does not produce the actual subspace \(\operatorname{im}d_2\) in any chosen coordinates. The raw degree-three parity panel before invariants has 92,540,928 components after active Morita, with 566,912 of transverse weight zero. The source two-singlet count is independently recovered as one from each of the 44 and 84 factors.

## What can and cannot be run cheaply

Once assembled in **one** coordinate system, the linear test is only a \(14\times76\) column-span comparison: the two \(14\times38\) evaluation matrices and the same representative in the actual quotient. No closure equation is imposed on all operator columns. Membership of the closed, non-exact \(v\) already tests closure and non-exactness of the selected combination. A separating dual row would settle a failed span.

The bottleneck is upstream, not elimination of that small matrix. The archive does not give the 38 evaluated intertwiners with pure-spinor quotient coefficients, their left action on both \(N=8\) singlets, or the 12 independent exact columns in the same transverse coordinates as \(v\). The measured raw weight spaces make a direct basis construction unsuitable for this no-large-job gate. A new reduced invariant-tensor basis and contraction join, rather than a denser rank solve, is needed. No exact span, separating row, or single-operator witness is asserted.

If the span passes after such an assembly, the single-operator test is \(v\in\operatorname{im}(aL_{44}+bL_{84})\) on \(\mathbb P^1\). The rank comparison must use the augmented pencil at its generic rank and at every exceptional point, including infinity. A positive complex result would still require an actual tensor of rank one, reconstruction of the exact correction, and a separate reality check. No such test can use only the character dimensions in this note.

The [reproducible character script](../scripts/offshell11/count_quartic_pure_spinor_raw_n8.py) and [exact count receipt](scalar-superfield-pure-spinor-raw-n8-dimensions-20261201.json) use small integer weight histograms. The replay is byte-identical. No new source, gauge, weight, or large compute was used.
