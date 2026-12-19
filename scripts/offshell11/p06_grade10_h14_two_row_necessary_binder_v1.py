#!/usr/bin/env python3
"""Bind two independently correction-clean grade10 h14 selector rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PREFIX = "actual-image-curvature-fourform-grade10-"
FILES = {
    "selected": "h10-row1-3-h12-joint-selected-binder-v1.json",
    "source": "full38-stream-rank.json",
    "raw_rank": "h14-two-row-raw-rank-independent-v1.json",
    "row1": "h14-full17-row2452-1641-dual-v1.json",
    "row1_audit": "h14-full17-row2452-1641-independent-v1.json",
    "row2": "h14-full17-row27031-5739-dual-v1.json",
    "row2_audit": "h14-full17-row27031-5739-independent-v1.json",
    "n11_1": "h14-h13-n11-row2452-1641-screen-v1.json",
    "n11_1_audit": "h14-h13-n11-row2452-1641-independent-audit-v2.json",
    "n13_1": "h14-h13-n13-row2452-1641-screen-v1.json",
    "n13_1_audit": "h14-h13-n13-row2452-1641-independent-audit-v2.json",
    "controls_1": "h14-h13-row2452-1641-unrestricted-controls-independent-v1.json",
    "n11_2": "h14-h13-n11-row27031-5739-screen-v1.json",
    "n11_2_audit": "h14-h13-n11-row27031-5739-independent-audit-v2.json",
    "n13_2": "h14-h13-n13-row27031-5739-screen-v1.json",
    "n13_2_audit": "h14-h13-n13-row27031-5739-independent-audit-v2.json",
    "controls_2": "h14-h13-row27031-5739-unrestricted-controls-independent-v1.json",
}
LOWER = BASE / "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json"
OUT = BASE / (PREFIX + "h14-two-row-necessary-binder-v1.json")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = {key: BASE / (PREFIX + value) for key, value in FILES.items()}
    paths["lower"] = LOWER
    data = {key: json.loads(path.read_text()) for key, path in paths.items()}
    assert all(item["passed"] for item in data.values())
    for index, literal in ((1, [2452, 1641]), (2, [27031, 5739])):
        assert data[f"row{index}"]["unit_input_output"] == literal
        for n in (11, 13):
            screen = data[f"n{n}_{index}"]
            assert screen["unit_input_output"] == literal and screen["radical_degree"] == n
            assert screen["all_sectors_zero"]
            assert sum(entry["raw_target_weight_columns"] for entry in screen["entries"]) == (186679 if n == 11 else 24484)
    full_rows = [data[f"row{index}"]["full38_raw_target_row"] for index in (1, 2)]
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector] for vector in
                 data["selected"]["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 13 and rank(basis, 38) == 13
        projected = [[sum(Fraction(row[i]) * vector[i] for i in range(38))
                      for vector in basis] for row in full_rows]
        assert rank(projected, 13) == 2
        kernel = nullspace(projected, 13)
        assert len(kernel) == 11
        remaining = [[sum(vector[j] * basis[j][i] for j in range(13)) for i in range(38)]
                     for vector in kernel]
        assert rank(remaining, 38) == 11
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in remaining]
                 for witness in data["source"]["branches"][sign]["image_witnesses"]]
        assert rank(image, 11) == 3
        branches[sign] = {
            "selected_source_dimension_before": 13,
            "selected_source_dimension_after": 11,
            "nonnull_fhat_image_rank_after": 3,
            "projected_rows_on_selected13": [[str(x) for x in row] for row in projected],
            "remaining_full38_source_basis": [[str(x) for x in vector] for vector in remaining],
        }
    report = {
        "schema": "p06-grade10-h14-two-row-necessary-binder-v1",
        "passed": True,
        "literal_rows": [[2452, 1641], [27031, 5739]],
        "complete_h13_ambient_correction": "N13+sN11+s^2N9+s^3N7+s^4N5+s^5N3+s^6N1",
        "new_raw_target_weight_zero_per_row": {"N13": 24484, "N11": 186679},
        "inherited_lower_correction": "Both identical literal rows are independently certified correction-zero for N9/N7/N5/N3/N1 in grade14 h10. Multiplication by s preserves zero.",
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths.values()},
        "scope": "Necessary two-row h14 reduction on the homogeneous grade10 strict regular-G4 common A' family: selected source 13 to 11 in both signs, while normalized-nonnull image rank stays three. No full grade10 exclusion, mixed-grade, or higher-height claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
