# All ambient rotation pairs pass against the corrected reference

**Result.** All 36 rotation pairs pass on both slots of all five input families, using the saved first homotopies. The reference is the actual geometric compact term minus the removed active/quadratic bracket, not the raw Lorentz bracket or zero.

For the even rotation comparison write \(N'_a f-fn_a=dB_a+B_ad\). The pair discrepancy uses
\[
 T_{ab}=N'_a B_b-N'_b B_a+B_a n_b-B_b n_a.
\]
The compact reference acts strictly in the saved representation: the genuine equivariant cochains carry the same compact labels, and the checker verifies the conversion of each spectator matrix to physical input labels on all 78 slots. For each ordered radical product in the remaining reference, use \(-R_iH_j+H_iq_j\) with its literal signed coefficient from the relative operator audit. Replacing the reference by the geometric compact term alone would omit these terms.

The actual Cartan defect is \(O=T_{ab}-T_{\rm ref}+fK\), with \(dO+Od=0\); the free graded calculation is checked in the [pullback audit](p05_full32_cartan_ambient_rotation_pullback_audit-20261203.md). Here \(K\) is the saved relative row division and vanishes on parameters. The calculation uses all 36 exterior pair labels directly, without a highest-weight sampling assumption.

| Input | Supports of literal \(O_s\), in increasing normal order | Supports of genuine ghost-zero \(J_s\) | Supports of regular \(J_e\) |
|---|---:|---:|---:|
| Scalar | 0; 648; 22,348 | 0; 1,152 | 22,348 |
| Vector | 276; 26,000; 493,180 | 552; 41,600 | 493,348 |
| Vector-family spinor | 6,660; 278,488; 0 | 11,840 | 278,656; 0 |
| Scalar-family spinor | 576; 64,916; 0 | 1,152 | 65,060; 0 |
| 36 | 27,576; 1,094,392; 0 | 49,024 | 1,094,392; 0 |

For each required order the opposite active Clifford labels determine the candidate uniquely. All 32 active and radical lambda coefficients are verified, including the subtraction of the leading primitive's normal derivative at order one for length-two inputs. The actual parameter coefficients satisfy \(O_s=dJ_s-\delta^mJ_e\). The field identity \(dJ_e=O_e\) follows exactly by coefficient cancellation in \(dO+Od=0\) on the torsion-free cochain module. The arbitrary-field gauge audit is separate.

[Exact receipt](p05_full32_cartan_ambient_rotation_pairs-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_ambient_rotation_pairs.py).
