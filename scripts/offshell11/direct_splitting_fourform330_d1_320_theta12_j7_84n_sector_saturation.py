#!/usr/bin/env python3
"""Exact saturation of the j7 invariant sector reached by k7/84n sources."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    rank_path = BASE / "theta12_j7_j5scalar_selected_rank_12p_v1.json"
    target_path = BASE / "theta11_target_highest_fast_j4_16.json"
    pair_path = BASE / "theta11_pair_j4_16.json"
    swap_path = BASE / "theta11_j7_theta12_k8_swap_canary_independent_v1.json"
    relation_path = BASE / "theta10_j0123_lift_relation_basis.json"
    rank = json.loads(rank_path.read_text())
    target = json.loads(target_path.read_text())
    paired = json.loads(pair_path.read_text())
    swap = json.loads(swap_path.read_text())
    relations = json.loads(relation_path.read_text())
    assert all(x["passed"] for x in (rank, target, paired, swap, relations))
    assert rank["correction_rank"] == rank["correction_plus_two_source_rank"] == 18
    assert target["multiplicity"] == paired["exterior_highest_copies"] == 18
    assert swap["target_swapped_degree"] == [7, 4]
    _, action = batch.probe.actions()
    forms = old.form_adapter("84", "84n")
    w = json.loads(batch.W.read_text())["highest_covectors"]
    responses = {}
    for target_type in ("16", "128"):
        for copy, covector in enumerate(w[target_type]["covector_rows"]):
            out = defaultdict(lambda: [0, 0])
            for flat, wr, wi in covector:
                a, alpha = divmod(flat, 32)
                for beta in range(16, 32):
                    for form, ar, ai in action[a, alpha, beta]:
                        for ext, er, ei in forms.get(form, ()):
                            qr, qi = wr*ar-wi*ai, wr*ai+wi*ar
                            out[beta, ext][0] += er*qr-ei*qi
                            out[beta, ext][1] += er*qi+ei*qr
            responses[target_type, copy] = {
                key: tuple(value) for key, value in out.items() if any(value)
            }
    first = responses["16", 0]
    second = responses["16", 2]
    assert len(first) == len(second) == 26
    assert first.keys() == second.keys()
    assert all(first[key] == tuple(-x for x in second[key]) for key in first)
    assert all(not responses["16", copy] for copy in (1, 3))
    assert all(not responses["128", copy] for copy in (0, 1))

    labels = [tuple(value) for value in relations["source_labels"]]
    displayed_source_support = {}
    for free in (30, 31):
        found = []
        for index, _ in relations["fifty_joint_relations"][free]:
            if index < 249:
                continue
            for source_index, coefficient in relations["p0_kernel_vectors"][index-249]:
                if labels[source_index][0] == 7 and coefficient != [0, 1]:
                    found.append(labels[source_index])
        assert found and all(label[:3] == (7, "84", "84n") for label in found)
        displayed_source_support[str(free)] = found

    report = {
        "schema": "direct-splitting-fourform330-theta12-j7-84n-sector-saturation-v1",
        "passed": True,
        "preaction_nonzero_keys_per_w16_copy":
            [len(responses["16", copy]) for copy in range(4)],
        "preaction_nonzero_keys_per_w128_copy":
            [len(responses["128", copy]) for copy in range(2)],
        "w16_copy0_equals_negative_copy2_all_26_keys": True,
        "k7_84n_full_target_support": "W16 copy0 minus copy2 only",
        "j7_exterior_type16_multiplicity": 18,
        "selected_coordinate_masks": len(rank["target_masks"]),
        "selected_k7_84n_correction_rank": 18,
        "full_invariant_sector_saturated": True,
        "displayed_j5_scalar_source_k7_support": displayed_source_support,
        "bindings": {str(path.relative_to(ROOT)): digest(path)
                     for path in (rank_path, target_path, pair_path,
                                  swap_path, relation_path, batch.W)},
        "boundary": (
            "Surjectivity is only onto the 18-dimensional invariant j7 target "
            "sector reached by a k7/84n source, namely W16 copy0 minus copy2. "
            "It does not assert full j7 correction surjectivity for arbitrary "
            "external source branches or a completed first lift."
        ),
    }
    output = BASE / "theta12_j7_84n_sector_saturation_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output),
                      "correction_rank": 18,
                      "target_capacity": 18}))


if __name__ == "__main__":
    main()
