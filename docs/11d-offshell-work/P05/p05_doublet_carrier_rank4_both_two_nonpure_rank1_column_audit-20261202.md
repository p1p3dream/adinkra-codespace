# Literal rank-one columns at unequal deviation pivots

The archived `lines()` normalizes each invisible deviation by its first pivot, but does not divide the amplitude response. On \(U1234\)-R5-L1 the corrected scale-free emitter multiplies all four literal columns by the same unit \(z_L z_R\); the quadratic emitter instead uses the original normalized deviation columns and undivided amplitudes.

The control evaluates the actual emitted column circuit against `lines()` in the split field \(\mathbb F_{13}\), \(i\mapsto5\). It is synthetic profile-compatible data with \(n_L=(1,2,1,1)\), \(n_R=(1,2,1,2)\), not an archived witness or a sample of the fixed-left characteristic-zero slice. The first deviation pivots are 12 and 11 and the common scalar is 2. The graph inverse is checked first, as are the four normalized deviation graph blocks.

| Comparison | Left amplitude | Left deviation | Right amplitude | Right deviation |
|---|---:|---:|---:|---:|
| Corrected scale-free vs. twice `lines()`: matching rows | 12/12 | 12/12 | 12/12 | 12/12 |
| Normalized quadratic vs. `lines()`: matching rows | 12/12 | 12/12 | 12/12 | 12/12 |
| Historical scale-free vs. corrected: differing rows | 12 | 0 | 10 | 0 |

The common-factor and reciprocity check is exact over characteristic zero. Linearity of the joined solve takes each normalization factor through its entire column. Multiplying every column by one unit preserves the same projective scale vector and the same equation \(s_L t_L=s_R t_R\). The historical unequal factors would instead require weighted reciprocity \(z_R s^{\rm old}_L t_L=z_L s^{\rm old}_R t_R\) in those historical coefficient variables. They do not give an unweighted physical test.

Corrected scale-free solver-input SHA-256: `5a30c3640c8f9925613c20c76cad527d9e9c09c027f1a7b6df50883ff968a017`. This matches the input previously run and the archived copy. The canonical quadratic emitter gives `f3947827729985767de92ab70be4a9ef5996ef000aab8a8cb5e4540c9303d4e7`; the literal running input `42aa30ad5a41b3bc86d6cae8c5c8589b7c92825678917fe3ffe745601085e9cf` differs only in indentation.

Historical amplitude-coupled notes are marked superseded for reciprocity. Their receipts are preserved. This is a column-normalization audit, not a new elimination or a normal candidate. No solver was launched or restarted. The fixed-left slice remains closed by the projection-only certificate 1ce3faf3.

[Replay](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_column_audit.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_column_audit-20261202.json) · [Corrected solver input](rank1-U1234-R5-L1-corrected-scale-free.sing).
