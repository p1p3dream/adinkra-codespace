#!/usr/bin/env python3
"""Reproject five literal h8 rows onto the independently corrected h6 kernel."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h6-corrected-binder-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h8-five-full-target-preflight-v2.json",
    "actual-image-curvature-fourform-grade10-h8-q2-dual-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-q2-two-extra-dual-independent-audit-v2.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-binder-v1.json"
SOURCE_NAMES = ["q2-theta14-00010-copy1", "q2-theta14-00010-copy2", "q2-theta14-10100"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = [BASE / name for name in NAMES]
    h6, h6_ind, archived, q2_first, q2_extra, ambient = [json.loads(p.read_text()) for p in paths]
    assert all(d["passed"] for d in (h6, h6_ind, archived, q2_first, q2_extra, ambient))
    assert h6_ind["producer_sha256"] == sha(paths[0])
    rows = archived["selected_rows"]
    assert rows == ambient["selected_rows"]
    assert [[r["input"], r["output"]] for r in q2_first["rows"] + q2_extra["rows"]] == rows
    values = archived["nine_source_raw_target_matrix"]
    assert len(values) == 5 and all(len(row) == 9 for row in values)
    for i, entry in enumerate(q2_first["rows"] + q2_extra["rows"]):
        assert values[i][:3] == [entry["source_values"][name] for name in SOURCE_NAMES]
    # The primitive q2 receipts each independently use both exterior transpose
    # stages: unit -> filtered N8 split -> formal. The six dressed columns are
    # direct literal grade14 filtered-source targets, not the faulty q3 h6 dual.
    for d in (q2_first, q2_extra):
        assert "transpose-forward" in d["scope"] and "inverse-transpose" in d["scope"]
    assert ambient["ambient_h7_correction"] == "N7+sN5+s^2N3+s^3N1"
    for path, digest in ambient["bindings"].items():
        assert sha(ROOT / path) == digest, path
    idx = archived["nine_source_indices"]
    assert idx == [1, 2, 3, 16, 17, 18, 30, 35, 37]
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in v] for v in h6["branches"][sign]["corrected_full38_source_basis"]]
        assert len(basis) == 22 and rank(basis, 38) == 22
        matrix = [[sum(row[k] * basis[j][idx[k]] for k in range(9))
                   for j in range(22)] for row in values]
        assert rank(matrix[:3], 22) == 3
        assert rank(matrix, 22) == 5
        kernel = nullspace(matrix, 22)
        residual = [[sum(v[j] * basis[j][i] for j in range(22)) for i in range(38)]
                    for v in kernel]
        assert len(residual) == rank(residual, 38) == 17
        assert all(sum(row[k] * v[idx[k]] for k in range(9)) == 0
                   for row in values for v in residual)
        branches[sign] = {
            "corrected_post_h6_dimension": 22,
            "five_row_rank_on_corrected_basis": 5,
            "first_three_row_rank_on_corrected_basis": 3,
            "necessary_remaining_dimension": 17,
            "corrected_full38_source_basis": [[str(x) for x in v] for v in residual],
        }
    out = {
        "schema": "p06-grade10-h8-corrected-post-h6-five-row-binder-v1",
        "passed": True,
        "scope": "Five literal h8 target rows, with independently audited two-rotor primitive q2 and direct dressed source paths, and same-row complete h7 ambient correction zeros, give a necessary 22-to-17 reduction from the corrected h6 basis in both signs. No later selector or family verdict.",
        "selected_rows": rows,
        "nine_source_indices": idx,
        "nine_source_raw_target_matrix": values,
        "source_path_audit": {
            "primitive_q2": "two exterior transpose stages independently replayed on all five rows",
            "dressed_six": "direct grade14 filtered split-to-unit forward source and literal PBW targets",
            "old_q3_h6_one_rotor_path_used": False,
        },
        "ambient_h7_correction": ambient["ambient_h7_correction"],
        "raw_columns_per_row": ambient["raw_columns_per_new_row"],
        "branches": branches,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in paths},
    }
    OUT.write_text(json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
