# Rows 84 through 87: distinct gauge batch

Five new genuine gauge columns project to **(0, 0, 0, 0)** modulo 65521 on the fixed natural row order **84, 85, 86, 87**. This is separate from the earlier 28 direct-mode zeros. The verified 84-row unit **52470** and all 336 selected cross cells are unchanged.

| New group | Rights | Row-84 folded packet rank | Charged moves |
|---|---:|---:|---:|
| Scalar 21111, left 0, radical | 0 and 1 | 108 | 5,155,726 |
| Symmetric-traceless 22100, left 0, full | 2 | 171 | 6,333,771 |
| Scalar 21111, left 0, active | 0 and 1 | 59 | 120,477 |

The support gate uses the full compressed row-84 Schur fold, not the raw row. Each group had only four missing literal rows per right copy. It reused the saved literal prefix and shared the packet compression and left seed across compatible rights. A nonzero literal check and the normalized right pairing were verified in every group. Nonempty packet support does not imply a nonzero projected column.

The projected and target-augmented ranks are **0 and 1** on this tested span, with no pivots. The unit covector on row 84, **(1, 0, 0, 0)**, separates the target by **38958**. No larger prefix or rank ceiling is claimed. Direct 22000 remains parked. No upper, source or closed-fold replay was used.

[Audit](p05_full32_metric_d9_genuine_panel84_87_gauge_cache_audit-20261203.json) · [Literal batch](p05_full32_metric_d9_genuine_panel84_87_gauge_cache-20261203.json).
