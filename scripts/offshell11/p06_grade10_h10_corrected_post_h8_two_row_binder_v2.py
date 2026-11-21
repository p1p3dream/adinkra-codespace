#!/usr/bin/env python3
"""Reproject two correction-clean h10 rows onto corrected h6+h8 16-plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-full-active-two-row-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h10-q1-pair-dual-v1.json",
    "actual-image-curvature-fourform-grade10-h10-q3-four-source-dual-v1.json",
    "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json",
    "actual-image-curvature-fourform-grade10-h10-missing-index22-two-row-dual-v1.json",
    "actual-image-curvature-fourform-grade10-h10-index22-two-rotor-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h10-index32-original-forward-independent-v1.json",
    "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
    "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v1.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = [BASE / name for name in NAMES]
    h8, h8_ind, old, old_ind, q1, q3, ambient, idx22, idx22_ind, idx32_ind, manifest, stale = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (h8, h8_ind, old, old_ind, q1, q3, ambient,
                                           idx22, idx22_ind, idx32_ind, manifest, stale))
    assert h8_ind["producer_sha256"] == sha(paths[0])
    assert old_ind["bindings"][str(paths[2].relative_to(ROOT))] == sha(paths[2])
    rows = old["selected_rows"]
    assert [(entry["input"], entry["output"]) for entry in rows] == [(2452, 1641), (27031, 5739)]
    assert [(entry["input"], entry["output"]) for entry in q1["rows"]] == [(2452, 1641), (27031, 5739)]
    assert [(entry["input"], entry["output"]) for entry in q3["rows"]] == [(2452, 1641), (27031, 5739)]
    assert "two exterior dual transforms" in q3["scope"]
    assert "two-stage d16 q3" in q1["scope"]
    assert idx22_ind["producer_sha256"] == sha(paths[7])
    assert idx22["source_index"] == idx32_ind["source_index"] - 10 == 22
    assert [(r["input"], r["output"]) for r in idx22["rows"]] == [(2452, 1641), (27031, 5739)]
    assert [(r["input"], r["output"]) for r in idx32_ind["rows"]] == [(2452, 1641), (27031, 5739)]
    targets = [entry["full38_target_row"][:] for entry in rows]
    for k in range(2):
        assert targets[k][22] == targets[k][32] == 0
        targets[k][22] = idx22["rows"][k]["raw_target_value"]
        targets[k][32] = idx32_ind["rows"][k]["value"]
    assert [(r[22], r[32]) for r in targets] == [(-86169600, -28723200), (0, 0)]
    # Full generic h10 candidate inventory, not the stale old residual's active set.
    candidates = []
    for i, item in enumerate(manifest["ordered_columns"]):
        q, degree, explicit = item["q"], item["formal_degree"], item["s_power"]
        for radical in range(17):
            twice_order = q - 1 + radical - degree // 2
            if (0 <= degree - radical <= 16 and twice_order % 2 == 0
                    and twice_order // 2 >= explicit and radical + twice_order == 10):
                candidates.append(i)
    assert candidates == [0, 4, 5, 6, 7, 8, 9, 19, 20, 21, 22, 23, 24, 31, 32, 33, 36]
    assert all(len(row) == 38 for row in targets)
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in row] for row in h8["branches"][sign]["corrected_full38_source_basis"]]
        assert len(basis) == rank(basis, 38) == 16
        live = [i for i in candidates if any(vector[i] for vector in basis)]
        assert live == [0, 4, 5, 6, 7, 8, 9, 22, 24, 32, 33, 36]
        assert q3["rows"][0]["source_values"]["q3-theta16-20100-s0-copy3"] == 0
        assert q3["rows"][1]["source_values"]["q3-theta16-20100-s0-copy3"] == 0
        projected = [[sum(target[i] * vector[i] for i in range(38)) for vector in basis]
                     for target in targets]
        assert rank(projected, 16) == 2
        kernel = nullspace(projected, 16)
        residual = [[sum(coeff[j] * basis[j][i] for j in range(16)) for i in range(38)]
                    for coeff in kernel]
        assert len(residual) == rank(residual, 38) == 14
        assert all(sum(target[i] * vector[i] for i in range(38)) == 0
                   for target in targets for vector in residual)
        branches[sign] = {
            "corrected_post_h8_dimension": 16,
            "two_row_rank": 2,
            "necessary_remaining_dimension": 14,
            "corrected_full38_source_basis": [[str(x) for x in vector] for vector in residual],
        }
    result = {
        "schema": "p06-grade10-h10-corrected-post-h8-two-row-binder-v2",
        "passed": True,
        "scope": "Complete live-source h10 rows, including formerly omitted higher jets at indices22 and32, on the corrected 16D necessary source plane have rank2 with same-row complete h9 correction zero in both signs, leaving a new exact 14D necessary plane. The old v1 zero-filled row and selected15 basis are superseded. Later heights and full selector remain open.",
        "selected_rows": [[entry["input"], entry["output"]] for entry in rows],
        "full38_target_rows": targets,
        "all_generic_h10_candidate_indices": candidates,
        "live_indices_on_corrected16": [0, 4, 5, 6, 7, 8, 9, 22, 24, 32, 33, 36],
        "supersedes_old_zero_filled_v1_sha256": sha(paths[11]),
        "source_path_audit": {"q3_primitive": "two exterior dual transforms",
                              "q1_primitive": "pair contractor calibrated against independent two-stage q3",
                              "dressed": "grade14 inherited literal target rows"},
        "ambient_h9_correction": "inherited independently audited same literal grade14 h10 rows",
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
