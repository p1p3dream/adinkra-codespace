# Why another single adjacent channel cannot remove this split

Seal `8350f3dca772463860f65551c16e963095a7ebc70d7f0bebf5adc00dbca73314` certifies the exact fixture-level Lefschetz join. All four modes pass, with zero sanitizer errors and identical payloads. The result is local and synced.

The surviving six-arrow projector P=diag(1,1,0,0,0) selects primitive exterior degrees {4,6}. Its complement selects {10,12,14}. The first two literal fixtures mix the primitive eigenvectors; the proof uses their full Gram and mixed Gram, not an incorrect individual eigenvector assumption.

The exact reduced operator is T=G^-1 A, where the report exports G_ij=<x_i,x_j> and A_ij=<x_i,L Lambda x_j>. G is diagonal and nonsingular. A has no 2-by-3 cross entries. Its first two-dimensional reduced block has trace68 and determinant1120, hence eigenvalues40 and28. The last three literal fixtures have eigenvalues4,10,0, corresponding to primitive degrees12,10,14. All 283,790 coordinates satisfy [Lambda,L]x=2x. A literal mutation is detected.

Normal/memcheck/synccheck/replay: 0.234/0.413/0.373/0.193 seconds. Device data stayed below the enforced32MiB ceiling.

## Extension consequence

Wedge and invariant contraction change primitive degree by only +/-1. A complete Lorentz-isotypic target projection preserves primitive degree. Therefore any single adjacent outgoing/adjoint loop changes primitive degree by at most two and cannot connect source primitive6 to source primitive10. Another exhaustive scan of these one-step loops would not decide the surviving projector.

This conclusion does NOT cover an arbitrary partial target-copy projection, derivative/momentum coupling, or the full source constraints. Nor does it prove a full supermultiplet splitting.

## Smallest ready longer path

Use another source vertex rather than another loop at the same vertex:

    01002 (five copies) -- shared11001 -- 20010 (four copies) -- 30001.

The necessary data already exist:

- Four degree14 20010 highest fixtures in `data/eleven_dimensional_spinor_bridge/level14_20010_highest_weight_kernel_{1..4}.i32le`.
- `results/adynkra_11d_second_momentum_full_maps/abstract_11001_from_20010.json`: 80 exact PBW records, coefficient bound192.
- Independent realization `results/eleven_dimensional_level18_embedded/abstract_11001_from_20010.json`.
- `results/adynkra_11d_second_momentum_30001_checkpoints/abstract_30001_from_20010.json`: 26 records, coefficient bound8.

The source20010 primitive levels are6,8,10,14. Target30001 primitive levels include7 and9, so this architecture can bridge the missing8 through genuine intermediate states. Nonzero coupling along that path remains to be computed; inventory does not prove it.

Next bounded deliverable: exact full-coordinate four-column degree15 wedge outputs for those two ready Clebsch circuits, complete raising and independent-association checks, and the shared11001 target join. Then test whether P extends to the new source vertex while respecting both invariant incoming adjoints. No new parent, no physicalF/K diversion, and no unbounded auxiliary tower are required.
