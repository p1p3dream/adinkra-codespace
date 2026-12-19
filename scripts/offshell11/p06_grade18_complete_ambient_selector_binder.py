#!/usr/bin/env python3
"""Bind the complete grade18 strict regular-source selector obstruction."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade18-complete-ambient-selector-no-go.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(x):
    (a, b, c), (d, e, f), (g, h, i) = x
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def main():
    names = {
        "source": "actual-image-curvature-fourform-grade18-full-eight-stream-rank.json",
        "source_audit": "actual-image-curvature-fourform-grade18-full-eight-independent-audit.json",
        "hooks": "actual-image-curvature-fourform-grade18-hook-ambient-n1-selector-gate.json",
        "hooks_audit": "actual-image-curvature-fourform-grade18-hook-combined-independent-audit.json",
        "geometry": "actual-image-curvature-fourform-grade18-h4-geometric-three-row-independent-audit.json",
        "n1": "actual-image-selector-grade18-h4-n1-weight-row-shortcut.json",
        "n1_audit": "actual-image-selector-n1-all20-grade18-h4-rows.json",
        "n3_character": "actual-image-selector-n3-ambient-total768-independent-character.json",
        "n3_wedge": "actual-image-selector-n3-radical-wedge-independent-audit.json",
        "n3_controls": "actual-image-selector-grade18-h4-n3-native-word-independent-controls.json",
    }
    for row in ("first", "second", "third"):
        names[f"n3_{row}"] = f"actual-image-selector-grade18-h4-n3-{row}-row-shortcut.json"
        names[f"n3_{row}_audit"] = f"actual-image-selector-grade18-h4-n3-{row}-row-independent-audit.json"
    paths = {key: BASE / name for key, name in names.items()}
    data = {key: json.loads(path.read_text()) for key, path in paths.items()}
    assert all(data[key].get("passed") for key in data)
    source = data["source"]
    plus = source["branches"]["plus"]
    minus = source["branches"]["minus"]
    assert plus["source_constraint_rank"] == minus["source_constraint_rank"] == 3
    assert plus["source_constraint_nullity"] == minus["source_constraint_nullity"] == 5
    assert plus["integer_kernel_basis"] == minus["integer_kernel_basis"]
    assert plus["image_rank_on_constrained_kernel"] == minus["image_rank_on_constrained_kernel"] == 3
    assert data["hooks"]["constrained_source_kernel_dimension"] == 5
    assert data["hooks"]["hook_coefficients_in_kernel_basis"] == {"K3_q3": 13, "K4_q4": 104}
    assert data["hooks"]["K4_height0_target"] == [54817, 26898, -256988160]
    assert data["hooks"]["K3_height2_target"] == [54817, 26898, 1713254400]
    rows = data["geometry"]["rows"]
    expected_pairs = [(54817, 26898), (5864, 27070), (27031, 5739)]
    assert [(x["input"], x["output"]) for x in rows] == expected_pairs
    matrix = [x["geometric"] for x in rows]
    determinant = det3(matrix)
    assert determinant == data["geometry"]["determinant"] == 450475082463609744865099776000
    expected_n3_counts = [1197, 2447, 2447, 4791, 13602]
    for row_key, pair in zip(("first", "second", "third"), expected_pairs):
        producer = data[f"n3_{row_key}"]
        audit = data[f"n3_{row_key}_audit"]
        producer_entries = [x for x in producer["entries"] if "sector" in x]
        assert [(x["unit_input"], x["unit_output"]) for x in producer_entries] == [pair] * 5
        assert [x["target_weight_columns_scanned_until_first_hit"] for x in producer_entries] == expected_n3_counts
        assert all(x["first_nonzero_raw_weight_basis"] is None for x in producer_entries)
        audit_entries = audit["entries"]
        assert [x["raw_target_weight_columns"] for x in audit_entries] == expected_n3_counts
        assert all(x["all_rows_zero"] for x in audit_entries)
        assert audit["input_sha256"][str(paths[f"n3_{row_key}"].relative_to(ROOT))] == sha(paths[f"n3_{row_key}"])
    n1_entries = [x for x in data["n1"]["entries"] if "sector" in x]
    assert len(n1_entries) == 15
    assert all(x["first_nonzero_raw_weight_basis"] is None for x in n1_entries)
    assert [sum(x["target_weight_columns_scanned_until_first_hit"]
                for x in n1_entries[5*j:5*(j+1)]) for j in range(3)] == [636] * 3
    assert data["n3_character"]["total_type768_multiplicity"] == 140
    assert data["n3_wedge"]["actions_checked"] == 143360
    report = {
        "schema": "p06-grade18-complete-ambient-selector-no-go-v1",
        "passed": True,
        "source_constraint_rank_both_branches": 3,
        "source_kernel_dimension_both_branches": 5,
        "generic_nonnull_longitudinal120_image_rank_both_branches": 3,
        "hook_elimination": {"K4": "height0 nonzero, no negative correction",
                             "K3": "height2 nonzero, complete ambient N1 correction row zero"},
        "geometric_h4_rows": matrix,
        "geometric_h4_determinant": determinant,
        "h3_correction_inventory": {"N1_times_s_raw_weight_columns_per_row": 636,
                                    "N3_raw_weight_columns_per_row": 24484,
                                    "N3_total_type768_highest_multiplicity": 140,
                                    "three_row_correction_functionals": "zero on each complete raw target-weight basis"},
        "conclusion": "The five-dimensional constrained-source family has zero selector-compatible line on the tested common regular physical84 parameter A'=w1 wedge B: two hook coefficients are eliminated at h0/h2, and the remaining three geometric coefficients by the correction-proof h4 rank3 minor. Consequently this grade18 family cannot inject physical-null84 while satisfying the selector.",
        "scope": "This excludes only the specified grade18 strict regular-G4 source category with the saved Morita presentation and physical-null selector. It does not cover image-only descent, mixed grades, nonregular poles, compensators, other parents, or off-shell completion.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths.values()},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
