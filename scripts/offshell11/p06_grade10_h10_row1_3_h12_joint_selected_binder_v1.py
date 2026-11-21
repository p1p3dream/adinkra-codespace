#!/usr/bin/env python3
"""Exact joint selected h10 row1 to3 and h12 row0 to2 source kernel."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
H10_PRIOR = BASE / "actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
H10_NEW = BASE / "actual-image-curvature-fourform-grade10-h10-full17-row1-3-dual-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
CONTROLS = BASE / "actual-image-curvature-fourform-grade10-h10-h9-row1-3-unrestricted-controls-independent-v1.json"
CORRECTIONS = tuple(BASE / f"actual-image-curvature-fourform-grade10-h10-h9-n{n}-row1-3-screen-v1.json"
                    for n in (1, 3, 5, 7, 9))
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    prior, h12, new, source, controls = [json.loads(p.read_text()) for p in
                                         (H10_PRIOR, H12, H10_NEW, SOURCE, CONTROLS)]
    assert all(x["passed"] for x in (prior, h12, new, source, controls))
    correction = [json.loads(p.read_text()) for p in CORRECTIONS]
    expected = {1: 636, 3: 24484, 5: 186679, 7: 477743, 9: 477743}
    for n, data in zip(expected, correction):
        assert data["passed"] and data["radical_degree"] == n
        assert data["unit_input_output"] == [1, 3] and data["all_sectors_zero"]
        assert sum(row["raw_target_weight_columns"] for row in data["entries"]) == expected[n]
        assert all(row["all_rows_zero"] for row in data["entries"])
    full_row = new["full38_raw_target_row"]
    assert len(full_row) == 38
    h12_row = h12["full38_raw_target_row"]
    branches = {}
    for sign in ("plus", "minus"):
        basis15 = [[Fraction(x) for x in v]
                   for v in prior["branches"][sign]["remaining_source_basis"]]
        basis14 = [[Fraction(x) for x in v]
                   for v in h12["branches"][sign]["remaining_source_basis"]]
        assert len(basis15) == 15 and rank(basis15, 38) == 15
        assert len(basis14) == 14 and rank(basis14, 38) == 14
        projected_h10 = [sum(full_row[i] * v[i] for i in range(38)) for v in basis15]
        projected_h12 = [sum(h12_row[i] * v[i] for i in range(38)) for v in basis15]
        assert rank([projected_h10, projected_h12], 15) == 2
        projected_h10_on_14 = [sum(full_row[i] * v[i] for i in range(38)) for v in basis14]
        assert rank([projected_h10_on_14], 14) == 1
        kernel13 = nullspace([projected_h10, projected_h12], 15)
        assert len(kernel13) == 13
        remaining = [[sum(vector[j] * basis15[j][i] for j in range(15))
                      for i in range(38)] for vector in kernel13]
        assert rank(remaining, 38) == 13
        assert all(sum(full_row[i] * v[i] for i in range(38)) == 0 and
                   sum(h12_row[i] * v[i] for i in range(38)) == 0 for v in remaining)
        image = [[sum(Fraction(w["row"][i]) * v[i] for i in range(38)) for v in remaining]
                 for w in source["branches"][sign]["image_witnesses"]]
        assert rank(image, 13) == 3
        branches[sign] = {"prior_selected_source_dimension": 15,
                          "joint_h10_h12_selected_row_rank": 2,
                          "new_h10_row_rank_on_prior_h12_14d": 1,
                          "joint_selected_source_dimension": 13,
                          "nonnull_fhat_image_rank_on_joint_kernel": 3,
                          "projected_h10_row_on_15d": [str(x) for x in projected_h10],
                          "projected_h12_row_on_15d": [str(x) for x in projected_h12],
                          "remaining_source_basis": [[str(x) for x in v] for v in remaining]}
    result = {"schema": "p06-grade10-h10-row1-3-h12-joint-selected-binder-v1",
              "passed": True, "branches": branches,
              "complete_h9_ambient_raw_target_weight_zero": expected,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (H10_PRIOR, H12, H10_NEW, SOURCE, CONTROLS, *CORRECTIONS)},
              "scope": "Producer exact joint selected-row rank on the certified h10-selected15D family. Literal h10 row1 to3 has full N9+sN7+s²N5+s³N3+s⁴N1 raw type768 ambient zero, so together with prior correction-clean h12 row0 to2 it would give necessary 15-to13 in both branches. The normalized nonnull image rank remains three. Independent full N7/N9 correction replay and full17 target audit remain pending; no promotion or grade-ten no-go yet."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
