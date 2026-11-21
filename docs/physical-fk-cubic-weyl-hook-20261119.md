# Complete cubic Weyl symbol for the bounded hook test

19 November 2026. This note concerns the bounded \(F_X A G\) hook test on the fixed exterior-degree-twelve, momentum-degree-two source. It does not supply the complete physical \(F\), its target quotient, or a kernel verdict.

## Two terms at the same bidegree

Let \(A\) be an even Weyl symbol, \(g\) the derivative in \(G\), \(f\) the derivative in \(F_X\), and \(B(f,g)=\{D_f,D_g\}/2\). Write \(w_x,c_x\) for right exterior insertion and right Clifford contraction on the Weyl symbol. The inner derivative acts on the right as \(w_g+c_g\). The outer derivative acts on the left after an odd intermediate. Its sign can be chosen to retain the archived outer **right wedge** sign. In that common convention the outer derivative acts as \(w_f-c_f\). Thus the single-contraction coefficient is

\[
w_f c_g-c_f w_g = w_f c_g+w_g c_f-B(f,g)I.
\]

The first term is the inner \(p^3D^{11}\) response followed by an outer wedge. The second and third are the outer contraction. The identity term is required even when \(f=g\); omitting it loses the contraction of the two added derivatives. The arranged formula reuses the same spinor-mask replacement for both nonidentity terms, with a separate unchanged-mask contribution. A reversal of the common outer sign negates the entire response, not just one route. An ascending ordered-word symbol is a different basis. Its one-contraction coefficients can only be compared after converting the leading Weyl wedge as well.

## The physical momentum rows must merge

The commuting momentum coefficient is indexed by a sorted cubic triple, not a source pair together with a distinguished contraction axis. The 726 route labels map to 286 cubic monomials. For example, \(([0,1],2)\) and \(([1,2],0)\) both give \(p_0p_1p_2\) and can cancel. The archived functional hashes the pair and axis separately, so one cannot recover this cancellation by summing its already-sketched rows. That archive is a diagnostic, not a full cubic obstruction. This does not change the \(p^2D^{14}\) response, which has no added momentum axis.

## Reference and controls

The sparse reference in `src/p3_weyl_hook_response.rs` retains the full exterior mask, sector, hook coordinate and sorted cubic until after summation. It uses the pinned primal modular tables on the opt-in profile, with the half-anticommutator for Weyl multiplication. An independent ordered-word test explicitly antisymmetrizes the source, normal-orders all words, and subtracts the leading wedge's contribution to the ordered lower degree. A degree-twelve control cancels two nonzero split-momentum contributions at all three pinned primes. The canonical sketch is independent of the route, prime and coefficient-column number.

## CUDA parity

The device plan merges the two replacement schedules and adds an unchanged-mask schedule. All three pinned primes gave the same common integer lift with denominator 26,880. The plan has 7,981,056 entries, including 124,704 unchanged-mask entries; the largest absolute scaled coefficient is 840. Each source-key and gauge-channel pair shares its exact local accumulation across all three primes and active columns.

On Stonkbot, the stand-alone CUDA canary using the corrected primal tables matched 988,416 Gaussian residues, of which 49,785 were nonzero. The four input keys are selected controls, not a complete PBW word or production column. Memory, race, and synchronization checks reported zero errors. The [canary receipt](../results/fk_eq40_20261031/primal-cubic-weyl-gpu-canary/receipt.json) has SHA-256 9de5e368098b5fb0631d12473b15f4ac9fe80c55ad0c9f3f28ef700802e2f9f1.

A physical sketch has 109,824 rows with the current sector, gauge, and bucket counts, compared with 278,784 axis-retaining rows. A nonzero minor in a verified sketch gives a lower bound on the unsketched hook rank; a surviving sketch kernel still needs unsketched verification. Application as a physical exclusion also requires the source and gauge routing to be bound to the physical complex.

## Production PBW replay and first exact minor

The persistent CUDA kernel now accepts exact reduced source unions directly from the production PBW lowering stream. Prime, column and row order is explicit in the binary artifact. The worker publishes additive word ranges with exact source and result digests. It accumulates rows on the device until the range completes. It does not rerun the old axis-retaining contraction or the quadratic contraction.

For group zero, a fresh full run read all **6 words and 48,048 terms** from the certified source, with the same source group, PBW plan and term digest reported by the earlier worker. Fresh replays of ranges \([0,1)\) and \([1,6)\) sum exactly to the full result in all three fields: **329,472** Gaussian residues, including **58,752** nonzero entries. The full group took 3.84 seconds after shared plan construction, including 1.84 seconds in cubic CUDA kernels. This is a pilot, not a whole-run throughput estimate.

Exact CUDA elimination selected a nonzero \(1\times1\) minor at all three primes. A separate verifier reread the original matrix cells and checked the determinants. This proves rank one for the **single completed column** in the cubic sketch, not rank 77 or the physical kernel. The [replay receipt](../results/fk_eq40_20261031/primal-cubic-stream-replay/replay-receipt.json) has SHA-256 4dda3ea600098ad188a9326d2c96677c932fbeed3585af901b8b7cf95b558d40. Raw CUDA results remain on Stonkbot under `~/adynkra-runs/primal-cubic-stream.vXsow4`.

## Shared leading and cubic stream

An optimized worker now shares one PBW source traversal and the reduction of each source batch into the three fields across both curvature symbols. The leading kernel folds opposite insertion orders into one pair schedule, using 644,304 common integer entries. Both kernels keep their accumulated rows on the device for the whole range. On group zero the joint output agrees with 76,032 authenticated leading residues from the earlier run and 329,472 residues from the stand-alone cubic run. The [joint replay receipt](../results/fk_eq40_20261031/primal-joint-stream-replay/replay-verified.json) has SHA-256 b60fee166da45619c3059456515736f59998c8c1a59b33fd2ef44b245abe0cad.

The cubic diagnostic now has exact rank three on columns 0 through 2 in all three fields. These are not physical quotient columns: the [highest-target truncation check](physical-fk-highest-target-routing-gate-20261119.md) shows that the common target slice generates curvature on a genuine pure gauge that the full hook kills. The optimized architecture and completed diagnostic columns are retained, but the physically relevant next run must use covectors taken after the complete target hook.
