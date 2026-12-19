# Structural support pruning completes the traceless 21111 block modulo 65521

Keep the exact 75-row fit with unit 34532 and the final functional S. At each exterior node keep the union of every local packet support and the structural preimages of all child masks. This is done before any packet-dot cancellation. If a child key is required, every parent key with a nonzero transition to it lies in the parent mask. Induction from the intersection of the highest seed and the root mask therefore preserves each individual packet dot. Signs are evaluated by the literal exterior action on retained forward transitions.

| Traceless full-quadric block | Structural mask preflight | Result |
| --- | --- | --- |
| 31111, one left and seven right copies | Live entry cap at node 1431: 2,000,003 vs 2,000,000, at 8,157,678 counted moves including preparation | No forward or right contraction |
| 21111, one left and ten right copies | 1,121,336 mask entries over 255 nodes, largest node 12,226; 7,299,613 moves including preparation | Selected bounded route |

For 21111, the pruned exterior pass retained 565,840 transitions and discarded 209,411. It metered 775,251 candidate transition entries and 544,418 packet-dot terms. The independent non-root literal branch (one actual lowering edge) reproduces all 21 packet dots at node 1, including nonzero entries. The original preflight reached the small left table and exposed the separate one-dimensional Gram storage case; the saved comparison was reused, the transient small left data reconstructed with the corrected Gram case, and the large branch not reopened.

The symmetric-Gram backsolve and seed assembly cost 9,060 counted moves. One right transpose tests the entire right multiplicity panel, not one right descent per copy. It uses the predecessor's occupation multiplicity on the sorted symmetric slots; 128 coefficients agree against literal five-slot action. It metered 47,597 predecessor probes and 47,597 right transitions. Every raw norm was independently verified a unit, and the first two normalized S values match the cached zero controls. The ten normalized raw S residues are **all zero modulo 65521**. The whole block used 8,738,153 moves, or 9,699,118 including the supplemental literal comparison, under the unchanged cap.

This is coverage of the selected multiplicity block at the good prime, not a characteristic-zero image exclusion. The 31111 block and other unread sectors remain open. There is no 76-minor and no 76–79 panel.

[Arithmetic audit](p05_full32_metric_d9_genuine_pruned_sector_dual-20261203.json) · [Block ledger](p05_full32_metric_d9_genuine_pruned_sector_dual-20261203-ledger.json) · [Two-shape preflight](p05_full32_metric_d9_genuine_pruned_sector_dual-20261203-preflight.json) · [Exterior dot table](p05_full32_metric_d9_genuine_pruned_sector_dual-20261203-left-table.json) · [Literal branch check](p05_full32_metric_d9_genuine_pruned_sector_dual-20261203-literal-branch.json).
