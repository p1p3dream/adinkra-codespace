# Frozen grade-23 null curvature: exact preceding packets and joint rank bounds

19 November 2026. Scope: the same pinned nonzero null momentum, unchanged $H_{320}\oplus\Psi$, neither hook, and one minimal 256-dimensional active Clifford column. The [full grade-25 calculation](physical-fk-frozen-null-full-source-grade25-20261119.md) is already exact.

## Metric and top three-form packet

The three ordinary metric packets have radical degrees 14, 13 and 12, giving 120, 5,040 and 81,900 formal rows. The top three-form packet $n\wedge C'_{14}$ adds 4,320. The [47 exact sparse device solves](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g23-preceding-sparse-GPU.json) initially miss one formal row in a single $H_{+1}$ block. The [lower-frame closure](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g23-preceding-cokernel-closure.json) uses the exact GPU pivot columns and checks its left annihilator against all 39,312 source columns. The response from $H_{-1}$ raises the rank of the fixed-null-transverse metric block from 315 to 316 in a single active derivative. The sixteen formal derivatives occupy distinct source XOR classes. The selected class has only one such derivative and its action is invertible on the active Clifford column. The preceding metric and $C'$ packets therefore have exact joint rank **23,393,280**. The metric alone has exact rank **22,287,360**.

The sparse wire contains only sorted nonzero coefficient cells, and the dense residue matrix is reconstructed and eliminated on the GPU. The 47 preceding matrices require 97,997,168 wire bytes rather than 6,944,206,080 bytes of dense unsigned 16-bit input, a reduction by a factor of about 71 before transport compression. All sixteen earlier grade-25 transverse and top-form matrices match the independently staged dense cells exactly.

## Remaining matter packets

The high-frame $(T,b)$ map reaches at least 28,560 of 52,080 formal rows, independent of all preceding outputs. This gives another 7,311,360 actual directions. The independent target rank of the Rarita residual $U=P T_9\nabla C_{12}$ is 61,516 per active coefficient. Altogether the exact target ceiling is **52,473,856**.

The first 32 of the 90 matter-containing highest-weight sectors attain their joint ceilings on the literal source. Their independently conditioned $U$ contribution is at least **5,497,769**, separate from the $(T,b)$ lower bound. The resulting [whole-source rank interval](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g23-ordinary-rank-interval.json) is **36,202,409 to 52,473,856**. The remaining sectors use the exact GPU projector and are not included in the lower bound until their residues and ranks are verified. None of these null-fibre ranks constructs the missing regular polynomial gauge arrows.

The next seven verified device solves also reach their ceilings. This brings the completed count to **39 of 90**, the independently conditioned $U$ bound to **8,284,477**, and the best full-source lower bound to **38,989,117**. The sparse scatter and elimination also passed memory and synchronization checking with zero errors on an actual grade-25 control at its independently known exact rank.

## Exact full-source closure

The baseline device pass reached the joint ceiling in 77 of the 90 matter-containing highest-weight sectors. The thirteen outstanding sectors lost one to three copies each. In each of those sectors, literal \(H_{-1}\) columns were added, keeping the previous metric packets and top form rows in the solve. To preserve the earlier \(n\)-transverse metric, new columns were corrected within each input Fock state using an exact local pivot basis. The staged calculation replays every cancellation over \(\mathbf F_{257}\), with local metric pivot size at most 81. The higher \(n^2\) packet cannot change on that boost block. The same device positive-root projector then checks all simple raising residuals and eliminates the joined matrix; no deficit remains. The [first two](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g23-lower-frame-first2-GPU.json) and [remaining eleven](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g23-lower-frame-rest-GPU.json) joins reach their respective ceilings. A nonzero prime-field minor is a characteristic-zero lower bound; in each sector it meets the independent representation and target-rank upper bound.

The exact leading metric and form packets give 23,393,280 directions. The actual joint highest-weight matter contributions add 29,080,576 at fixed preceding outputs, including all 15,748,096 target Rarita residual directions. The new exact rank is **52,473,856**.

| Frozen grade-23 quantity on one minimal active column | Exact dimension |
|---|---:|
| Full typed source | 263,674,880 |
| Joint ordinary curvature rank | **52,473,856** |
| Ordinary curvature kernel | 211,201,024 |
| Ordinary vector gauge image | 12,579,840 |
| Ordinary curvature kernel modulo vector gauge | **198,621,184** |

The [sealed calculation](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-grade23-complete-ordinary-kernel.json) authenticates the upper and lower receipts and every corrected sector. Source dimensions use boost multiplicities \(16,144,144,16\) plus the independent scale, tensoring by the corresponding radical exterior degree and the active factor of 256. The vector gauge map injects at the pinned nonzero momentum and has boost multiplicities \(1,9,1\). This is the null-fibre curvature kernel modulo the ordinary vector gauge, not the regular polynomial off-shell gauge complex.
