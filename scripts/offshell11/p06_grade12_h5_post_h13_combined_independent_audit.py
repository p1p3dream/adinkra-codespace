#!/usr/bin/env python3
"""Independent exact one-row h5 selector gate on the post-h13 five-plane."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = {
    "producer": "actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction.json",
    "target": "actual-image-curvature-fourform-grade12-h5-post-h13-target-independent-audit.json",
    "n4": "actual-image-curvature-fourform-grade12-h5-post-h13-n4-row4-independent-audit.json",
    "n2": "actual-image-curvature-fourform-grade12-h5-post-h13-n2-row4-independent-audit.json",
    "n2_control": "actual-image-curvature-fourform-grade12-h5-post-h13-n2-row4-positive-independent-audit.json",
    "n0": "actual-image-curvature-fourform-grade12-h5-post-h13-n0-row4-independent-audit.json",
}
OUT = BASE / "actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    reports = {key: json.loads((BASE / name).read_text()) for key, name in FILES.items()}
    assert all(report["passed"] for report in reports.values())
    target, n4, n2, n0, producer = (reports[x] for x in ("target", "n4", "n2", "n0", "producer"))
    assert target["all_three_split_and_unit_payloads_exact_cell_equal"]
    assert target["independent_pair_factorized_source_to_split_and_split_to_unit"]
    assert target["Fhat_output1641_reverse_row"] == [[1641, 660], [2454, -660]]
    assert target["four_times_normalized_combination"] == [16395, -2448320, 881395200]
    assert target["gcd_primitive_combination"] == [3, -448, 161280]
    witness = Fraction(target["combined_witness_input4_output1641"]) / 4
    assert witness == -96798346444800
    for branch in ("plus", "minus"):
        projection = target["independent_post_h13_h5_source_projection"][branch]
        assert projection["basis_dimension"] == 5 and projection["h5_coordinate_rank"] == 1
        assert projection["nonzero_basis_column"] == 4
        assert projection["active_coordinate_triple"] == [1049280, -39173120, 3525580800]
        assert producer["branches"][branch]["selected_h5_target_row_on_residual_basis"] == [
            "0", "0", "0", "0", str(witness)]
    assert [(x["sector"], x["raw_target_weight_columns"], x["all_rows_zero"])
            for x in n4["entries"]] == [
                ("44x128", 13286, True), ("84x128", 25932, True),
                ("128x44", 13286, True), ("128x84", 25932, True)]
    assert [(x["sector"], x["raw_target_weight_columns"], x["all_rows_zero"])
            for x in n2["entries"]] == [
                ("44x128", 836, True), ("84x128", 1733, True),
                ("128x44", 836, True), ("128x84", 1733, True)]
    assert n4["unrestricted_positive_control"]["exact_row_imaginary"] in ("-82.5", "-165/2")
    n2_control = reports["n2_control"]
    assert n2_control["exact_row"] == ["0", "165/2"]
    assert n0["rows"][0]["unit_input_output"] == [4, 1641]
    assert [(x["sector"], x["selected_Fhat_row"]) for x in n0["rows"][0]["sectors"]] == [
        ("84x128", [0, 0]), ("128x84", [0, 0])]
    assert producer["h4_correction_inventory"] == [
        {"radical_degree": 4, "s_power": 0, "raw_weight_columns": 78436},
        {"radical_degree": 2, "s_power": 1, "raw_weight_columns": 5138},
        {"radical_degree": 0, "s_power": 2, "highest_lines": 2}]
    receipt = {
        "schema": "p06-grade12-h5-post-h13-necessary-reduction-independent-audit-v1",
        "passed": True,
        "selected_unit_row": [4, 1641],
        "normalized_target_on_post_h13_basis": [0, 0, 0, 0, str(witness)],
        "complete_ambient_h4_correction_row_zero": True,
        "h4_raw_weight_counts": {"N4": 78436, "N2": 5138, "N0_highest_lines": 2},
        "necessary_source_dimension": {"before": 5, "after": 4},
        "scope": "Independent exact one-row necessary selector gate for strict homogeneous grade12 regular-G4 on common physical A'. Source target rank is certified by independent source projection and nonzero Fhat witness; the producer-only global target cell count is not needed. Complete ambient h4 correction is zero on this literal row. Higher heights, mixed grades, poles and full off-shell existence remain open.",
        "input_sha256": {str((BASE / name).relative_to(ROOT)): sha(BASE / name)
                         for name in FILES.values()},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
