# P04 correction: symmetric-hook gauge RHS

The claimed mixed W320/S32/W1408 first-jet exclusion is withdrawn. The same correction also withdraws the preceding mixed W320 and single-channel W1408 separator contradictions.

The selected gauge-row producer contracted the archived old path using `y_word` once per hook1 basis index. An off-diagonal hook1 index denotes a symmetric-dual basis element with **both** ordered orientations. The defining `accumulate_y` routine includes both; the gauge-row producer did not. Rebuilding the archived `BF` pairing from the pinned source array and the full `accumulate_y` action changes the three nonzero selected gauge RHS values:

| Gauge row | Stored RHS | Correct RHS |
| --- | ---: | ---: |
| seed 16 | -457,380 | 0 |
| seed 17 | -1,372,140 | 0 |
| seed 18 | 1,372,140 | 0 |

The other eight selected gauge RHS values remain zero. With these corrections, the exact RHS pairing of the 12-row W320 dual changes from -124,740 to **zero**. The first and second eight-row W1408 dual pairings change from 1,372,140 and -457,380 to **zero**. The duals still annihilate their tested source columns, but they are now consistency identities, not contradictions. Consequently the downstream W320/S32/W1408 exclusion binder has no valid no-go conclusion. The W1408 Hom-span, covariance, raw-column annihilation, and source-rank calculations are not altered by this RHS correction, although conclusions drawn from a claimed nonzero dual RHS are invalid.

The [correction receipt](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/p04_symmetric_hook_rhs_correction_v1.json) pins all source hashes and records every selected gauge-row contribution by irrep. A corrected producer then replayed all **31,744** selected gauge inputs. No augmented-only pivot appeared. The [corrected preflight](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_joint_selected_gauge_preflight_31744_v2.json) has rank 19. Adding the previous 16 reverse rows gives exact source and augmented rank **34/34** on the 35 selected rows, with the last hook1 reverse row dependent rather than contradictory. See the [exact selected-rank receipt](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_joint_corrected_selected_rank_v2.json). This does not solve all reverse equations or decide irreducibility. The next gate is a corrected joint solve or a new independent holdout.
