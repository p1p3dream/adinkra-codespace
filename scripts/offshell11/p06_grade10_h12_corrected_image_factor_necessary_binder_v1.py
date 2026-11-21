#!/usr/bin/env python3
"""Bind the corrected selected11 h12 image-factor necessary gate."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json"
GLOBAL = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-independent-v1.json"
FACTOR = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"
CONTROLS = [BASE / "actual-image-curvature-fourform-grade10-h12-corrected-image-factor-controls-independent-v2.json",
            BASE / "actual-image-curvature-fourform-grade10-h12-corrected-image-factor-controls-high-independent-v1.json"]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-binder-v1.json"
COUNTS = {1: 636, 3: 24484, 5: 186679, 7: 477743, 9: 477743, 11: 186679}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_checked(path):
    receipt = json.loads(path.read_text())
    assert receipt["passed"], path
    for relative, expected in receipt.get("input_sha256", {}).items():
        dependency = ROOT / relative
        assert sha(dependency) == expected, (path, dependency)
    return receipt


def main():
    assert not OUT.exists()
    source, global_rank, factor = [load_checked(path) for path in (SOURCE, GLOBAL, FACTOR)]
    controls = [load_checked(path) for path in CONTROLS]
    control_set = {(item["branch"], item["radical_degree"])
                   for receipt in controls for item in receipt["controls"]
                   if item["exact_weighted_output"] != ["0", "0"]
                   and item["exact_weighted_output"] == item["one_record_doubling_delta"]}
    assert control_set == {(sign, n) for sign in ("plus", "minus") for n in COUNTS}
    paths = [SOURCE, GLOBAL, FACTOR, *CONTROLS]
    branches = {}
    for sign in ("plus", "minus"):
        assert global_rank["branches"][sign]["joint_h12_h14_global_raw_rank"] == 11
        assert global_rank["branches"][sign]["h12_global_all_input_raw_rank"] == 9
        assert factor["branches"][sign]["raw_rowspace_intersection_dimension"] == 1
        assert factor["branches"][sign]["nonnull_fhat_rank_on_selected_row_kernel"] == 2
        weights = factor["branches"][sign]["primitive_integer_target_weights"]
        assert len(weights) == 9 and weights[-1] != 0
        sectors = {}
        for n, expected_count in COUNTS.items():
            producer_path = BASE / f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n{n}-{sign}-preflight-v1.json"
            independent_path = BASE / f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n{n}-{sign}-independent-v1.json"
            producer, independent = load_checked(producer_path), load_checked(independent_path)
            assert producer["radical_degree"] == independent["radical_degree"] == n
            assert producer["branch"] == independent["branch"] == sign
            assert producer["primitive_weights"] == independent["primitive_weights_reconstructed"] == weights
            assert producer["all_sectors_zero"]
            assert independent["complete_raw_target_weight_basis_zero"]
            assert independent["complete_raw_target_weight_columns"] == expected_count
            assert producer["full_pbw_reverse_by_input"] == independent["full_pbw_reverse_by_input"]
            assert sum(entry["raw_target_weight_columns"] for entry in producer["entries"]) == expected_count
            assert sum(entry["raw_target_weight_columns"] for entry in independent["entries"]) == expected_count
            assert all(entry["all_rows_zero"] for entry in producer["entries"] + independent["entries"])
            sectors[str(n)] = {"complete_raw_target_weight_columns": expected_count,
                               "producer_sha256": sha(producer_path),
                               "independent_sha256": sha(independent_path)}
            paths.extend((producer_path, independent_path))
        branches[sign] = {
            "selected_source_dimension_before": 11,
            "selected_source_dimension_after_necessary_row": 10,
            "nonnull_fhat_image_rank_before": 3,
            "nonnull_fhat_image_rank_after_necessary_row": 2,
            "primitive_integer_target_weights": weights,
            "literal_rows": factor["branches"][sign]["literal_input_output_rows"],
            "complete_ambient_h11_sectors": sectors,
            "complete_ambient_raw_columns": sum(COUNTS.values()),
        }
    report = {
        "schema": "p06-grade10-h12-corrected-image-factor-necessary-binder-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Complete selected11 necessary image-factor gate for the homogeneous strict regular-G4 common physical-84 parameter. A corrected complete-source nine-literal-row h12 target functional lies in the normalized-nonnull Fhat rowspace, has rank one, and annihilates the complete ambient h11 correction N11+sN9+s^2N7+s^3N5+s^4N3+s^5N1 on all raw type768 target-weight columns. Independent full replays and nonzero unrestricted mutation controls cover every sector in both signs. Hence selected source dimension11 to10 and nonnull Fhat image rank3 to2 are necessary. This is not a complete grade10 selector or nonzero-image exclusion; other heights and correction quotients remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
