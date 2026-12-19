# Grade-14 regular four-form calibration

**Status:** exact eight-column geometric calibration. The complete grade-14 source family has 20 regular channels; the other 12 and the physical-null selector remain open.

The dual Koszul presentation gives 12 primitive and eight `s=p²`-dressed channels at homogeneous source grade `theta-2q=14`. Their complete irrep and multiplicity inventory is in [`actual-image-curvature-fourform-grade14-regular-source-manifest.json`](actual-image-curvature-fourform-grade14-regular-source-manifest.json). Eight channels have typed geometric Lefschetz representatives with formal degrees 16, 14, 12, 10, 8, 6, 4, 2. The exact cyclic bridge was replayed on every source mask; the source pairings are `B3·Z3=16` and `B4·Z4=-16`.

At normalized nonnull `p=z`, the eight GPU streams pass normal/replay/memcheck/synccheck byte identity and one-coefficient source mutations. On all 60,612 constraint rows in each branch, the eight-column `C_sigma` matrix has exact rank 3 and kernel 5. Adding `Fhat` gives rank 5, so the constrained **longitudinal120** image of this eight-column subfamily has rank 2. Both branches have the same integer kernel. An independent sparse parser rechecked all rows and modular rank witnesses.

This is not the complete grade-14 `C_sigma` kernel or image rank. The 12 missing Clebsch channels may change both. A null-selector test must use the regular parameter `A'=w1∧B`, `B=v2∧v3∧v4`, for which `P_G A'=p∧B/2`; using `p∧B` directly drops an essential factor of `s`.

Receipts: [manifest](actual-image-curvature-fourform-grade14-regular-source-manifest.json), [cyclic audit](actual-image-curvature-fourform-grade14-geometric-cyclic-independent-audit.json), [GPU rank](actual-image-curvature-fourform-grade14-geometric-stream-rank.json), [independent all-row replay](actual-image-curvature-fourform-grade14-geometric-stream-independent-audit.json).
