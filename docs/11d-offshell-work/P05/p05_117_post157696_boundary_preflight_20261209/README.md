# Conditional post-157696 boundary: two next source charts

If the index-3 spinor 157696 is excluded, t128≥4. The established charge arrows force t44≥3 and t84≥4. Thus the boundary pair is 44[3] and 84[4], not a conclusion about either occurring. If both occur, the same inequalities force thresholds (3,4,4). This preflight does not assume or establish the 157696 exclusion.

| Tower | B5 orthogonal highest | Exact dimension | Low j1,3,5,7 widths | Old / fresh current directions |
|---|---|---:|---|---|
| 44[3] | (5,2,0,0,0) | 91960 | 2,8,16,24 | 48 / 2 |
| 84[4] | (5,1,1,1,0) | 181545 | 4,16,30,40 | 88 / 2 |

B5→D5 gives `(a,b,0,0,0)` for 44[3], with a=2..5 and b=0..2. The dimensions by row are (54,320,770), (210,1386,4410), (660,4608,16380), (1782,12870,48510). For 84[4] the branches `(a,1,1,b,0)`, a=1..5,b=0..1, have dimensions (120,210), (945,1728), (4312,8085), (14784,28160), (42120,81081). Each is multiplicity one in its B5 source. Dimension 210 denotes different exact weights in the two towers.

The signed exterior character uses the actual odd abstract creator graph and both geometric halves. All even grades vanish, including j8. The actual fixed-chart deck exchanges j and 16−j and both geometric signs; all source fifth weights vanish. The positive deck counts are 50 and 90. The old/new exact selected character is compared branch by branch, geometry by geometry, in all 17 grades in reuse.log, not inferred by subtraction alone.

Only new nonzero low systems:
- 44[3] j7: g0 48510, g1 12870, one highest each. The new abstract branch 1782 has no highest direction at any grade.
- 84[4] j7: g0 42120, g1 81081, one highest each.

Unchanged highest charts may be rebound from the [28798 admission](../p05_117_28798_58344_admission_20261209/) (archive checksum manifest 3e4a174706179dad0537c2d7f977d5cf116d985abdeee3e5bd0ead8f9fe83ce9) and the [58344 highest chart](../p05_117_third_excited84_hom_frame_20261209/) (manifest f4313e920c08b82de761f8e0b1bf6ef526c3c46ee28e7fb1e2f706d1ff624c3d), only after all relevant bytes, weight, grade, geometry and chart conventions are pinned. No old marked vectors, transport, or physical values transfer. This package does not solve or duplicate any chart, marked atlas, or transport.

For replay compile count44.rs, count84.rs and reuse.rs separately with rustc --edition=2021 -O -C overflow-checks=yes. The first two print their exact rosters; pass the previous 28798 count.log, current roster44.log, previous 58344 roster.log and current roster84.log to reuse. No seed or physical reads.
