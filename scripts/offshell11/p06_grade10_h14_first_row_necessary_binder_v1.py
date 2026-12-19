#!/usr/bin/env python3
"""Bind the first correction-clean grade10 h14 selector row."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SELECTED = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
ROW = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-dual-v1.json"
ROW_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-independent-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
LOWER = BASE / "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json"
N11 = BASE / "actual-image-curvature-fourform-grade10-h14-h13-n11-row2452-1641-screen-v1.json"
N11_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-h13-n11-row2452-1641-independent-audit-v2.json"
N13 = BASE / "actual-image-curvature-fourform-grade10-h14-h13-n13-row2452-1641-screen-v1.json"
N13_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-h13-n13-row2452-1641-independent-audit-v2.json"
CONTROLS = BASE / "actual-image-curvature-fourform-grade10-h14-h13-row2452-1641-unrestricted-controls-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-first-row-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (SELECTED, ROW, ROW_AUDIT, SOURCE, LOWER, N11, N11_AUDIT, N13, N13_AUDIT, CONTROLS)
    selected, row, row_audit, source, lower, n11, n11_audit, n13, n13_audit, controls = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (selected, row, row_audit, source, lower,
                                            n11, n11_audit, n13, n13_audit, controls))
    assert row["unit_input_output"] == [2452, 1641]
    for n, screen in ((11, n11), (13, n13)):
        assert screen["radical_degree"] == n
        assert screen["unit_input_output"] == [2452, 1641]
        assert screen["all_sectors_zero"]
        assert sum(entry["raw_target_weight_columns"] for entry in screen["entries"]) == (186679 if n == 11 else 24484)
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector]
                 for vector in selected["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 13 and rank(basis, 38) == 13
        projection = [sum(Fraction(row["full38_raw_target_row"][i]) * vector[i]
                          for i in range(38)) for vector in basis]
        assert rank([projection], 13) == 1
        kernel = nullspace([projection], 13)
        assert len(kernel) == 12
        remaining = [[sum(vector[j] * basis[j][i] for j in range(13)) for i in range(38)]
                     for vector in kernel]
        assert rank(remaining, 38) == 12
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in remaining]
                 for witness in source["branches"][sign]["image_witnesses"]]
        assert rank(image, 12) == 3
        branches[sign] = {
            "selected_source_dimension_before": 13,
            "selected_source_dimension_after": 12,
            "nonnull_fhat_image_rank_after": 3,
            "row_projection_on_selected13": [str(x) for x in projection],
            "remaining_full38_source_basis": [[str(x) for x in v] for v in remaining],
        }
    receipt = {
        "schema": "p06-grade10-h14-first-row-necessary-binder-v1",
        "passed": True,
        "literal_row": [2452, 1641],
        "complete_h13_ambient_correction": "N13+sN11+s^2N9+s^3N7+s^4N5+s^5N3+s^6N1",
        "new_raw_target_weight_zero": {"N13": 24484, "N11": 186679},
        "inherited_lower_correction": "The identical literal row is independently certified correction-zero for N9/N7/N5/N3/N1 in grade14 h10. Multiplication by s does not alter its row functional.",
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Necessary first h14 selector equation on the homogeneous grade10 strict regular-G4 common A' source: selected source 13 to 12 in both signs, while normalized-nonnull image rank remains three. This does not exclude the full grade10 family or later-height and mixed-grade solutions.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
