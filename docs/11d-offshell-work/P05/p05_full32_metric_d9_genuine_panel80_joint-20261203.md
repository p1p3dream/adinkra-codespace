# Rows 80 through 83: the first incomplete pivot reaches the work cap

The [literal natural 80-row carry](p05_full32_metric_d9_genuine_final80_direct-20261203.md) remains valid with unit **27220 modulo 65521**. Its one disjoint extension committed **128 fresh cells of 32 current kernel pivots** in 50 checkpoints. On rows 80 through 83, the target is ((0,1107,0,13059)) and the contribution of those 32 kernel terms is ((45396,43029,35791,38915)).

The next current pivot, full-quadric two-form 31100, left 0 and right 2, has carry coefficient 40265. The shared right step used 10,944,049 moves, leaving 4,055,951 for the compact left step. The left step reached 4,055,952 at node 569 and committed none of this pivot's four entries. Six current kernel terms and the 41 nonzero raw top terms remain pending. Hence the saved partial contribution is **not** the full old witness, and there is no measured Schur residual or tested candidate rank for this panel. It gives neither an extension nor an image exclusion.

The run stopped under the unchanged 15,000,000-move cap. No restart, new source or prior top read was performed. The committed cells and exact failing stage are retained in the ledger.

[Checkpoint audit](p05_full32_metric_d9_genuine_panel80_joint-20261203.json) · [Full run ledger](p05_full32_metric_d9_genuine_panel80_joint-20261203-ledger.json).
