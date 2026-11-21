# Physical F/K: vector hook descent and the leading closed-four-form obstruction

Date: 19 November 2026. Scope: the relative dual-spinor vector trial in the independent (H_{320},Psi) source, not a replacement of the frozen source convention and not a physical gauge quotient.

## Exact GPU gauge check

The [vector-variance audit](physical-fk-vector-gauge-variance-gate-20261119.md) established that the relative charge-conjugated spinor projector and scale variation (deltaPsi=p_aXi^a/11) reproduce the eleven component diffeomorphism directions in the metric. The new test checks the (X_{[2]}) and (X_{[5]}) hook constraints on that same vector trial.

The bare (DXi) terms vanish in these two projections: the rank-two and rank-five gamma bilinears are symmetric and have zero contractions with all eleven translation bilinears. For the trace correction, the signed-permutation support agrees entrywise under the trace and exterior decompositions. The GPU checks all 32 spinor columns of each tensor row for every vector parameter. In the matched relative variance, the projected correction vanishes before ordered-(D) reduction.

| Relative variance | (X_{[2]}) nonzero correction entries / checked | (X_{[5]}) nonzero correction entries / checked |
| --- | ---: | ---: |
| Frozen assembly | 82,720 / 212,960 | 1,049,664 / 1,788,864 |
| Matched dual trial | 0 / 212,960 | 0 / 1,788,864 |
| One sign mutation | 7,520 / 212,960 | 95,424 / 1,788,864 |

The nonzero counts in the frozen and mutation cases are **pre-PBW correction counts**, not counts of nonzero curvature rows after reduction. The corresponding zero statement in the matched case is stronger: the hooks annihilate the trial. Normal, repeat, memcheck, racecheck, and synccheck payloads were identical, with no reported sanitizer issue. The [exact receipt](../results/fk_eq40_20261031/vector-hook-fourform-gate.json) has SHA-256 `ecfa785e657749a6e04ddf3d779a4b0a6311333f9cb4f21c6ec226be7dc18d07`.

## The complete leading regular closed-four-form band

Use doubled engineering weights (w(H)=0, w(Psi)=w(D)=1, w(p)=2), and ask for a polynomial closed four-form of weight 3. This is the band of (dP_{40}). Closure acts as (epsilon=pwedge) and preserves exterior (D)-degree. For a (k)-form homogeneous of momentum degree (r), the ordinary polynomial Koszul homotopy (h=sum_aiota_apartial_{p_a}) gives (epsilon h+hepsilon=11+r-k): the constant term is (sum_aiota_a(e^awedge)=11-k), and the derivative term is the momentum Euler operator. Therefore the closed (p)-degree-zero pieces vanish, and any degree-one closed four-form is (pwedge(h G/8)).

The (H) (pD) block thus comes from a unique first-(D) Lorentz-equivariant three-form potential. Lower spinor labels transform in the dual representation; (Gamma_I C) contracts two such labels and the dual projector preserves this type. The Eq. (40) exterior projection is nonzero and spans the one-dimensional Hom space. The degree-one scalar block would require a constant equivariant map from a scalar to a three-form, which is zero. The independent scalar cannot cancel the (H) map.

The sole leading closed candidate has coefficient **(-1/88)** at (p_0D_{16}D_0Xi^0) in its (0123) curvature under the matched vector trial. Hence the leading closed-four-form gauge kernel is **zero in this test**, not just zero for a particular choice of normalization. This does not rule out a different gauge construction, a higher engineering band, a nonlocal map, additional source fields, or an independent super-three-form. Metric plus hook descent does not establish the gravitino branch or full physical (K).

The next regular potential band has eight equivariant channels: four (H D^3), three (H pD), and one (Psi D^2). The receipt verifies these by the exact signed Weyl-group character sum, not by counting guessed gamma formulas. Their gauge kernel and physical interpretation remain open.

## Measured CUDA performance

On the same Stonkbot workstation, the saved source-column benchmark returned identical CPU and CUDA outputs for 1,379,341 entries. Its timed passes were **11.960294 s CPU versus 8.711580 s CUDA**, or **1.373×**. This is one gauge-fixed source-column stage, not the physical 77-column solve. Binary SHA-256: `0f2a20efafaf159a479a004421a6e0bd7a4a083bdb08c7f49e03fdd4b169c2bf`.

For the new hook audit, the RTX 4090 batched 6,005,472 signed-entry checks in **0.619 to 0.622 ms device time** in two ordinary runs, excluding setup, transfer and certification. There is no same-gate CPU timing. Preparation, receipt validation, and the small character inventory are host work. Neither measurement is a claim that the GPU is saturated or a finish-time estimate for the whole program.

Reproduction: export the bound signed permutations with `python3 scripts/fk/seal_vector_hook_fourform_gate.py --export-gamma /tmp/gammas.bin`, compile `cuda/fk_vector_gradient_hook_variance_v1.cu` with `nvcc -O3 -lineinfo -arch=sm_89`, run `./probe /tmp/gammas.bin` and repeat under the three sanitizer tools. Run `python3 scripts/fk/seal_vector_hook_fourform_gate.py` to check the saved outputs and reproduce the receipt.
