# Exact GPU replay arithmetic bounds

Date: 2026-10-28. Design preflight only. No kernel was built, benchmarked or launched.

The frozen reports give maxima `|BF|<=2`, `|six_FB|<=3`, `|KB|<=2`, `|KF|<=1`, `|J9|<=96`, `|H9|<=108`. These maxima must be recomputed on device from the hashed arrays before relying on the bounds. The signed-permutation Clifford/charge payload gives `|TR|<=1`.

| Residual ingredient | Conservative absolute bound per coefficient |
| --- | ---: |
| Boson anticommutator with two 352-term inner sums | `2*352*2*3 = 4,224` |
| Boson anticommutator after `12*TR` subtraction | `4,224+12 = 4,236` |
| Fermion anticommutator with two 231-term inner sums | `2*231*3*2 = 2,772` |
| Fermion anticommutator after `12*TR` subtraction | `2,772+12 = 2,784` |
| `9` times the scaled fermion closure | `9*2,784 = 25,056` |
| `J9*KF`, 352-term inner sum | `352*96*1 = 33,792` |
| Fermion closure residual including `H9` | `25,056+33,792+108 = 58,956` |
| `R_p*KF` using the full signed-16-bit range for R | `352*32,767 = 11,533,984` |

All listed *single-coefficient* sums fit signed 32-bit integers even with the conservative dense inner dimensions. This supports exact integer kernels without FP32 or tensor-core numerical assumptions for those identities. It does not bound arbitrary later compositions, and any new term or scaling requires a new proof. Aggregate check and mutation counters must be 64-bit: the bosonic and fermionic closure grids contain 309,920,688 and 719,634,432 entries respectively.

The optimization target is not a dense 528-by-11-by-field-by-field closure buffer. BF and six_FB have signed-permutation-generated sparse incidence. Build compact per-charge/per-vector adjacency lists on device, tile output blocks and accumulate each coefficient exactly. Retain only 64-bit coverage/error counts, maxima and bounded first-witness records. Compare this sparse integer path against a separately proved exact tensor-core path on representative blocks; choose by measured throughput and VRAM, not by assumption. Run ordinary, sanitizer, mutation and independent small-control modes before promotion.

The read-only `sparse-closure-product-census-v1.json` now supplies exact adjacency counts from the hashed BF and six_FB arrays. BF has 19,712 nonzero cells; six_FB has 503,360. Across all 528 unordered charge pairs and 11 momentum axes, the two bosonic anticommutator products contain **29,086,208 nonzero input-product contributions**, versus 218,184,164,352 dense inner multiplies. The two fermionic products contain **48,438,720 contributions**, versus 332,471,107,584 dense inner multiplies. This is about 7,100 times fewer candidate input products in aggregate. Maximum product contributions for one charge-pair/momentum slice are 6,496 bosonic and 8,340 fermionic. These counts exclude translation, gauge, Euler and homotopy terms; they are not unique output-cell counts or a measured speedup. The full output grids still contain 309,920,688 bosonic and 719,634,432 fermionic cells and require a coverage proof without dense allocation. A GPU design should process sparse contributions in bounded tiles, then certify ungenerated cells are identically zero from the complete support inventory rather than equating a sparse event count with full closure coverage.

The same census gives concrete adjacency bounds for kernel sizing: each of the 32 BF charge blocks has exactly 616 nonzeros, with at most 3 per row and 4 per column; each of the 352 `six_FB` momentum/charge blocks has exactly 1,430 nonzeros, with at most 9 per row and 11 per column. These maxima are verified from the pinned payload, not assumed from representation counts. A compact signed-int8 value plus 16-bit index representation is plausible for an isolated kernel, but packing, memory traffic, tile occupancy and the treatment of added gauge/Euler terms still require measurement and a complete support proof.

The proposed first fixed slice `(alpha,beta,p)=(0,0,0)` has 5,976 bosonic and 8,340 fermionic nonzero input-product contributions across 53,361 and 123,904 output cells. Its exact two-cell controls in `minimal-closure-witnesses-v1.json` require a bosonic gauge contribution of `-144` and a fermionic Euler contribution of `-108`; omitting either fails. `p02-first-fixture-proposal.md` gives the bounded scope. These are input/legacy-control facts, not a new GPU kernel or replay.

For this slice, `first-slice-sparse-work-v1.json` also counts 9,918 nonzero J9/KF input-product contributions, 130 selected bosonic gauge-lift entries, 136 fermionic gauge-lift entries and 583 possible translation-diagonal cells. A one-path, full-grid adjacency design has 797,720 potential BF/six_FB/J9/KF lookups before short-circuiting zeros. These are design counts, not a GPU utilization or speed claim.

Its selected degree and coefficient maxima give sharper conservative absolute residual bounds: 792 for the scaled metric equation, 540 for the scaled three-form equation and 1,512 for the scaled fermion equation. Keep signed 32-bit accumulators for portability and headroom; these first-slice bounds do not certify later slices.

`gpu-coverage-design.md` proposes a full-grid first-slice GPU control that evaluates every output cell without allocating a dense result, while using sparse arithmetic inside each thread. This makes coverage count explicit before a faster support-union kernel is trusted. It is a design, not a benchmark or launch authorization.

Stonkbot's GPU allocation changes with its existing services; the latest read-only snapshot is in `resource-preflight.md`. Existing services are not to be evicted for this calculation without explicit approval. The remote staging tree has not been synchronized to this design.
