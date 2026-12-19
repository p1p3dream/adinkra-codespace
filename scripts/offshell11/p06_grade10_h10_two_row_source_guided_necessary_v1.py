#!/usr/bin/env python3
"""Exact two-row h10 rank by isolating inherited source coordinates."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-h8-three-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-all-block-inventory-v1.json",
    "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h10-active-coordinate-projection-v1.json",
    "actual-image-curvature-fourform-grade14-h8-q1extra-forward-dual-crosscheck.json",
    "actual-image-curvature-fourform-grade14-h8-four-geometric-global-independent-audit.json",
    "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-two-row-source-guided-necessary-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def main():
    paths = [BASE / name for name in NAMES]
    h8, h8_ind, inventory, inherited, coordinate, extra_forward, geometric_ind, correction_ind = [
        json.loads(path.read_text()) for path in paths
    ]
    assert all(x["passed"] for x in (h8, h8_ind, inventory, inherited, coordinate,
                                      extra_forward, geometric_ind, correction_ind))
    assert inherited["selected_rows"] == [[2452, 1641], [27031, 5739]]
    assert correction_ind["N9_raw_target_weight_columns_each_row"] == 477743
    extra_27031 = next(row for row in extra_forward["rows"]
                       if (row["input"], row["output"]) == (27031, 5739))
    assert extra_27031["actual"] == -195193405440
    assert geometric_ind["exact_global_target_rank"] == 2
    groups = coordinate["groups"]
    h2 = groups["first_h2_four"]
    h6 = groups["first_h6_seven"]
    h10 = groups["first_h10_six"]
    assert h10 == [0, 8, 9, 24, 33, 36]
    inherited_indices = [8, 9, 24, 33, 36]
    assert inventory["candidate_count"] == 17
    assert set(inventory["indices_by_first_height"]) == {"2", "6", "10"}
    target = [[Fraction(x) for x in row]
              for row in inherited["two_by_five_inherited_raw_target_matrix"]]
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vec]
                 for vec in h8["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 19 and rank(basis, 38) == 19
        assert all(v[i] == 0 for v in basis for i in h2)
        constraints = [[v[i] for v in basis] for i in [*h6, 0]]
        assert rank(constraints, 19) == 5
        isolated_coefficients = nullspace(constraints, 19)
        assert len(isolated_coefficients) == 14
        isolated = [[sum(coeff[j] * basis[j][i] for j in range(19)) for i in range(38)]
                    for coeff in isolated_coefficients]
        assert rank(isolated, 38) == 14
        assert all(v[i] == 0 for v in isolated for i in [*h2, *h6, 0])
        inherited_coord = [[v[i] for i in inherited_indices] for v in isolated]
        assert rank(inherited_coord, 5) == 5
        response = [[dot(row, coords) for coords in inherited_coord] for row in target]
        assert rank(response, 14) == 2
        minor = response[0][0] * response[1][1] - response[0][1] * response[1][0]
        expected = (Fraction(255852562003966033920000000, 191) if sign == "plus"
                    else Fraction(1099597793219303178240000000, 547))
        assert minor == expected
        branches[sign] = {
            "certified_post_h8_source_dimension": 19,
            "first_h2_source_coordinates_zero": True,
            "h6_and_primitive_h10_coordinate_constraint_rank": 5,
            "isolated_subspace_dimension": 14,
            "five_inherited_h10_coordinate_projection_rank_on_isolated_subspace": 5,
            "two_row_raw_target_rank_on_isolated_subspace": 2,
            "two_row_full_raw_target_rank_on_residual19": 2,
            "necessary_remaining_dimension": 17,
            "first_two_isolated_witness_source_vectors": [
                [str(x) for x in isolated[0]], [str(x) for x in isolated[1]]
            ],
            "first_two_witness_target_response_matrix": [
                [str(response[0][0]), str(response[0][1])],
                [str(response[1][0]), str(response[1][1])],
            ],
            "first_two_witness_minor": str(minor),
        }
    receipt = {
        "schema": "p06-grade10-h10-two-row-source-guided-necessary-v1",
        "passed": True,
        "status": "producer_pending_independent_audit",
        "scope": "Exact selected two-row h10 necessary rank on the certified post-h8 three-row 19D C_sigma source plane. The source-guided 14D subspace kills every first-h2 coefficient, all seven first-h6 coefficients, and primitive first-h10 index0; only five inherited first-h10 channels remain. Their exact two-row rank2 plus independent same-row complete ambient h9 correction zeros gives two necessary equations. Unknown h6 and primitive jets cannot lower rank on that isolating subspace. This does not construct the full 17D residual basis, assert the additional two h8 rows correction-clean, or close grade10.",
        "selected_rows": inherited["selected_rows"],
        "complete_h9_ambient_correction": "N9+sN7+s^2N5+s^3N3+s^4N1",
        "raw_N9_target_weight_columns_per_row": 477743,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
