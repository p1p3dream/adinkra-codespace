#!/usr/bin/env python3
"""Bind five compact full-basis swap audits and the preadjoint identity."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
CHARACTER = BASE / "theta11_j6_theta12_k7_character_independent_v1.json"
CANARY = BASE / "theta11_j6_theta12_k7_swap_canary_independent_v1.json"
PIVOTS = BASE / "theta11_j6_theta12_k7_swap_pivots_independent_v1.json"
PREADJOINT = BASE / "theta12_k7_preadjoint_radical_identity_independent_v1.json"
HODGE = BASE / "theta12_k7_hodge_branch_canary_independent_v1.json"
SECTORS = [("target", "16", 24, 166158), ("target", "128", 65, 104875),
           ("source", "36", 34, 181748), ("source", "84", 47, 144678),
           ("source", "126", 55, 114758)]
OUT = BASE / "theta11_j6_theta12_k7_full_swap_binder_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = [CHARACTER, CANARY, PIVOTS, PREADJOINT, HODGE]
    character, canary, pivots, preadjoint, hodge = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (character, canary, pivots, preadjoint, hodge))
    counts = []
    for family, label, multiplicity, width in SECTORS:
        path = BASE / f"theta11_j6_theta12_k7_full_swap_{family}_{label}_independent_v1.json"
        item = json.loads(path.read_text())
        assert item["passed"] and item["family"] == family and item["type"] == label
        assert item["basis_vectors_streamed"] == item["old_free_coordinate_rank"] == item["swapped_free_coordinate_rank"] == multiplicity
        assert item["weight_columns"] == width
        assert len(set(item["mapped_free_column_indices"])) == multiplicity
        assert item["all_basis_raising_residual"] == [0, 0, 0, 0]
        assert item["first_basis_explicit_raising_residual"] == [0, 0, 0, 0]
        assert item["exterior_swap_sign"] == (1 if family == "target" else -1)
        assert character["sectors"]["theta11_j6" if family == "target" else "theta12_k7"][label]["highest_multiplicity"] == multiplicity
        paths.append(path)
        counts.append({"family": family, "type": label, "multiplicity": multiplicity,
                       "weight_columns": width, "basis_support": item["total_old_basis_support"]})
    assert preadjoint["target_w320_row"] == "highest16 copy0 minus copy2"
    assert all(item["radical_beta_preadjoint_nonzero"] == 0 for item in preadjoint["sectors"])
    assert hodge["84p_form1_coevaluated_coefficient"] == 4
    assert hodge["84n_form1_coevaluated_coefficient"] == -4
    report = {
        "schema": "direct-theta11-j6-theta12-k7-full-swap-binder-independent-v1",
        "passed": True,
        "sectors": counts,
        "total_target_highest_copies": 89,
        "total_correction_highest_copies": 136,
        "physical_target_singlets": 226,
        "physical_correction_channels": 183,
        "k7_preadjoint_zero_for_w320_copy0_minus_copy2": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Complete abstract j6/k7 highest-basis transport by signed factor swap, with all old highest vectors streamed, free-coordinate independence and physical pivot/Hodge controls. Full raising zero follows an explicit universal tensor-factor conjugacy and exact bound old residuals; first vector of each sector is also expanded directly. The k7 preadjoint identity applies only to W320 highest16 copy0-minus-copy2 rows. No complete j6 target image, j4 scalar first-lift verdict or closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
