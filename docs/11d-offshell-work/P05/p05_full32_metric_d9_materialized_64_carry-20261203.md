# Literal carry of the 64-row unit

The two [folded pivots closing rows 61 and 62](p05_full32_metric_d9_genuine_fold_61_62_unit-20261203.md) now have literal carry entries. The auditor reconstructs the complete kernel square and reproduces the existing common unit **55197 modulo 65521** in natural row order. This materialization does not count as a new rank gain.

For each winning gauge, read only the 20 selected quotient rows of the earlier noncontiguous carry and recover its remaining two literal values from the two saved fold equations. The recovered raw block on rows ((61,62)), with the winning gauges in admitted order, is
[
egin{pmatrix}0&18568\13192&52137end{pmatrix}.
]
Subtracting the actual old carry reproduces the folded block (left(egin{smallmatrix}0&14850\40607&54988end{smallmatrix}ight)). The 31100 raw copy 3 is produced from its orthogonal copy and the already committed lower raw responses. Four disjoint ten-row contractions cover the 40 new literal cells; no committed cell is replayed. The largest contraction uses 12,726,232 moves under the unchanged cap. The four jobs total 45,114,212 moves in 60.90 s and 578,633,728 bytes peak RSS.

The ledger binds the 64 normalized pivot IDs, corrected kernel square, and modular witness weights for a disjoint panel beginning at row 64. The exact target ledger is unchanged. No source, atlas or top read was replayed.

[Carry ledger](p05_full32_metric_d9_materialized_64_carry-20261203-ledger.json) · [Arithmetic audit](p05_full32_metric_d9_materialized_64_carry-20261203.json) · [Replay driver](../../../scripts/offshell11/p05_full32_metric_d9_materialize_64_audit.py).
