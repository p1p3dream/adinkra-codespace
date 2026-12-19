#!/usr/bin/env python3
"""Independent source-guided h10 rank on the correction-clean h8 17-plane."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from p06_grade10_h10_source_guided_independent_audit_v1 import kernel, rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-h10-joint-independent-audit-v1.json"
NAMES = [
    "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-source-guided-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json",
]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rank(rows, width):
    return len(rref(rows, width)[1])


def main():
    paths = [BASE / n for n in NAMES]
    h8, h8ind, old, target_doc, ambient = [json.loads(p.read_text()) for p in paths]
    assert all(x["passed"] for x in (h8, h8ind, old, target_doc, ambient))
    assert ambient["N9_raw_target_weight_columns_each_row"] == 477743
    assert target_doc["selected_rows"] == [[2452, 1641], [27031, 5739]]
    target = [[Q(z) for z in row] for row in target_doc["two_by_five_inherited_raw_target_matrix"]]
    assert len(target) == 2 and rank(target, 5) == 2
    groups = old["candidate_indices_by_first_height"]
    assert groups["2"] == [19, 20, 21, 31]
    assert groups["6"] == [4, 5, 6, 7, 22, 23, 32]
    assert groups["10"] == [0, 8, 9, 24, 33, 36]
    inherited = [8, 9, 24, 33, 36]
    result = {}
    for sign in ("plus", "minus"):
        basis = [[Q(z) for z in vec] for vec in h8["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 17 and rank(basis, 38) == 17
        assert all(not vec[i] for vec in basis for i in groups["2"])
        constraints = [[vec[i] for vec in basis] for i in [*groups["6"], 0]]
        assert rank(constraints, 17) == 5
        coefficients = kernel(constraints, 17)
        assert len(coefficients) == 12
        isolated = [[sum(c[j] * basis[j][i] for j in range(17)) for i in range(38)]
                    for c in coefficients]
        assert rank(isolated, 38) == 12
        assert all(not vec[i] for vec in isolated for i in [*groups["2"], *groups["6"], 0])
        coords = [[vec[i] for i in inherited] for vec in isolated]
        assert rank(coords, 5) == 5
        response = [[sum(a * b for a, b in zip(row, c)) for c in coords] for row in target]
        assert rank(response, 12) == 2
        minor = response[0][0] * response[1][1] - response[0][1] * response[1][0]
        assert minor
        result[sign] = {
            "correction_clean_post_h8_dimension": 17,
            "isolating_constraint_rank": 5,
            "isolated_subspace_dimension": 12,
            "inherited_coordinate_rank_on_isolated": 5,
            "two_row_target_rank_on_isolated": 2,
            "first_two_isolated_witness_minor": str(minor),
            "necessary_remaining_dimension_at_most": 15,
        }
    report = {
        "schema": "p06-grade10-h8-h10-joint-independent-audit-v1", "passed": True,
        "branches": result,
        "selected_h10_rows": target_doc["selected_rows"],
        "ambient_h9_correction": "N9+sN7+s^2N5+s^3N3+s^4N1",
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Independent exact rank-two h10 source-guided gate on the certified correction-clean five-row h8 17D plane. A 12D subspace kills all first-h6 and primitive first-h10 source coordinates, leaving five inherited channels whose two literal target rows are independently normalized; complete same-row h9 ambient correction zeros are inherited from grade14. Thus the combined selected necessary dimension is at most 15. Unknown h10 jets elsewhere and later selector conditions remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
