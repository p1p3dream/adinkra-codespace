# Exact repair on the frozen 68-row panel by a new hook copy

**The second left copy at doubled highest weight 75111 repairs the manifest-28 obstruction.** Adjoining 75111;1,0 gives exact coefficient and augmented ranks **14 and 14** on all 68 rows. Direct substitution of a single joined coefficient vector gives 68 zero residuals.

The [holdout certificate](p05_full32_metric_d9_hook_collocation-20261203.md) distinguishes two failures before the new copy is admitted. The saved witness matches manifest 25, 26 and 27 but misses manifest 28 by 1957i/31050. Solving over its entire previously tested vector+cubic+15-hook span, including all 25 affine directions, still gives ranks 13 and 14. The normalized dual annihilates all 38 old coordinates and reads 1957i/31050 on the source.

Only then were unread hooks admitted on the same 68 frozen rows. Two previously deferred copies were recovered by exact, common-scale highest reconstruction, with all defining raising and trace equations checked. Their entire projected quotients vanish. The old projected-raising cap for 75333 remained parked. The next complete copy, 75111;1,0, pairs to 14245888i/18515 with the joined dual. Its shared coefficient is 315077/3846389760, so it supplies precisely the missing dual value. This is a second **left** multiplicity copy, with the same right copy index zero and the same certified physical hook polarization as the 64-row fit. The new solve also updates the old 75111;0,0 coefficient to -419209/12821299200.

The 41-coordinate witness order is the 38 old coordinates followed by 33311;0,0, 53111;0,2, 75111;1,0. Exact projection and all-panel substitution, not merely the dual read, establish membership. The nonzero 14-minor is

    66404184921433961447632525470251510442497440884522485493986947632201728
    / 29323735421655178070068359375

on zero-based rows (0,4,12,18,19,23,31,41,45,46,59,60,63,67). The arithmetic replay checks every saved quotient and verifies all 68 residuals. Eighteen hook copies have been read completely across the two stages; the remaining 29 are not classified. No source after manifest 28 was read, no covered source or top calculation was replayed, and no cap was increased. The fit does not decide the untested fixed-slice rows.

[Exact receipt](p05_full32_metric_d9_hook_fixed68-20261203.json) · [Arithmetic audit](p05_full32_metric_d9_hook_fixed68-20261203-audit.json) · [Selected native input](p05_full32_metric_d9_hook_fixed68-20261203-input.tgz). The checker is p05_full32_metric_d9_hook_read.py with the sealed holdout receipt supplied as --bound-panel.
