#!/usr/bin/env python3
"""Bounded exact signed factor-swap and physical pivot canaries."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_theta11_j6_theta12_k7_swap_canary_independent_v1 as prior
import direct_splitting_fourform330_d1_320_theta11_pair_sector as pair
import direct_splitting_fourform330_d1_320_theta11_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as guided
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
TARGET = BASE / "theta11_target_highest_fast_j4_16.json"
SOURCE = BASE / "theta12_source_highest_fast_k4_84.json"
TARGET_PIVOT = BASE / "theta11_pair_j4_16.json"
W320 = BASE / "theta9_w320_dual_pairing.json"
OUT = BASE / "theta11_j7_theta12_k8_swap_canary_independent_v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    target = prior.first_vector(TARGET)
    source = prior.first_vector(SOURCE)
    assert len(target) == 29679 and len(source) == 7606
    assert prior.raising_residual(target, 1) == [0] * 4
    assert prior.raising_residual(source, 1) == [0] * 4
    target_swap = prior.swapped(target, 1)  # (-1)^(4*7)=+1
    source_swap = prior.swapped(source, 1)  # (-1)^(4*8)=+1
    assert prior.raising_residual(target_swap, 1) == [0] * 4
    assert prior.raising_residual(source_swap, 1) == [0] * 4
    assert all(len(r) == 7 and len(a) == 4 for r, a, _ in target_swap)
    assert all(len(r) == 8 and len(a) == 4 for r, a, _ in source_swap)
    pivot = json.loads(TARGET_PIVOT.read_text())["exterior_pivot_rows"][0]
    old_key = (tuple(pivot["radical"]), tuple(pivot["active"]))
    coefficient = next(Fraction(*v) if isinstance(v, list) else Fraction(v)
                       for r, a, v in target if (tuple(r), tuple(a)) == old_key)
    assert coefficient == pivot["abstract_coefficient"] == -4
    spinor, _ = guided.source_maps()
    old_mask, old_phase = pair.mapped_mask(*old_key, spinor)
    new_mask, new_phase = pair.mapped_mask(old_key[1], old_key[0], spinor)
    assert old_mask == pivot["physical_mask"] and list(old_phase) == pivot["physical_phase"]
    assert old_mask.bit_count() == new_mask.bit_count() == 11
    assert (old_mask & 65535).bit_count() == 4
    assert (new_mask & 65535).bit_count() == 7
    w = json.loads(W320.read_text())["highest_covectors"]["16"]["covector_rows"][0]
    _, inverse = probe.action_tables()
    action = None
    for flat, wr, wi in w:
        a, alpha = divmod(flat, 32)
        for beta in range(32):
            if new_mask >> beta & 1:
                continue
            entries = inverse[a, alpha, beta]
            if not entries:
                continue
            form, ar, ai = entries[0]
            source_mask = new_mask | (1 << beta)
            orientation = -1 if (source_mask & ((1 << beta) - 1)).bit_count() % 2 else 1
            re, im = wr * ar - wi * ai, wr * ai + wi * ar
            if re or im:
                action = {"external_vector": a, "target_spinor": alpha,
                          "deleted_spinor": beta, "external_form_index": form,
                          "source_mask": source_mask, "target_mask": new_mask,
                          "derivative_orientation": orientation,
                          "projected_coefficient": [orientation * re, orientation * im]}
                break
        if action:
            break
    assert action and any(action["projected_coefficient"])
    paired, metric = batch.image.inverse_form_metric((0, 1, 2))
    assert paired == (6, 7, 8) and metric == -4
    report = {
        "schema": "direct-theta11-j7-theta12-k8-swap-canary-independent-v1",
        "passed": True,
        "target_first_seed_support": len(target),
        "source_84_first_seed_support": len(source),
        "target_swapped_degree": [7, 4],
        "source_swapped_degree": [8, 4],
        "target_and_swapped_raising_residuals": [0, 0, 0, 0],
        "source_and_swapped_raising_residuals": [0, 0, 0, 0],
        "target_factor_swap_sign": 1,
        "source_factor_swap_sign": 1,
        "target_pivot": {"old_mask": old_mask, "old_phase": list(old_phase),
                         "new_mask": new_mask, "new_phase": list(new_phase),
                         "abstract_coefficient": int(coefficient)},
        "physical_d0_action_cell": action,
        "external_84_hodge_control": {"input": [0, 1, 2], "paired": list(paired), "metric": metric},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (TARGET, SOURCE, TARGET_PIVOT, W320)},
        "scope": "One j4/type16 and one k4/type84 highest seed transported by exact signed factor swap to j7/k8, all four raising roots, one physical target mask and projected-action cell, and one external Hodge control. Complete j7/k8 bases and first-lift images remain open."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
