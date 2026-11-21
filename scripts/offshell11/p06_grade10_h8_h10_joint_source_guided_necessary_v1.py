#!/usr/bin/env python3
"""Exact joint h8 five-row and source-guided h10 two-row necessary rank."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json",
    "actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-two-row-source-guided-necessary-v1.json",
    "actual-image-curvature-fourform-grade10-h10-source-guided-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h10-all-block-inventory-v1.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-h10-joint-source-guided-necessary-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = [BASE / name for name in NAMES]
    h6,h6_ind,h8,h8_ind,h10,h10_ind,preflight,inventory = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (h6,h6_ind,h8,h8_ind,h10,h10_ind,preflight,inventory))
    assert h10["selected_rows"] == [[2452,1641],[27031,5739]]
    assert inventory["candidate_count"] == 17
    h2 = inventory["indices_by_first_height"]["2"]
    h6_indices = inventory["indices_by_first_height"]["6"]
    h10_indices = inventory["indices_by_first_height"]["10"]
    assert h10_indices == [0,8,9,24,33,36]
    five = h10_indices[1:]
    T = [[Fraction(x) for x in row] for row in preflight["two_by_five_inherited_raw_target_matrix"]]
    branches = {}
    for sign in ("plus","minus"):
        old = [[Fraction(x) for x in row] for row in h6["branches"][sign]["remaining_source_basis"]]
        new = [[Fraction(x) for x in row] for row in h8["branches"][sign]["remaining_source_basis"]]
        assert len(old) == 22 and len(new) == 17 and rank(new,38) == 17
        assert all(v[i] == 0 for v in new for i in h2)
        constraints = [[v[i] for v in new] for i in [*h6_indices,0]]
        assert rank(constraints,17) == 5
        coefficient_basis = nullspace(constraints,17)
        assert len(coefficient_basis) == 12
        isolated = [[sum(c[j]*new[j][i] for j in range(17)) for i in range(38)]
                    for c in coefficient_basis]
        assert rank(isolated,38) == 12
        coords = [[v[i] for i in five] for v in isolated]
        assert rank(coords,5) == 5
        responses = [[sum(row[k]*coord[k] for k in range(5)) for coord in coords] for row in T]
        assert rank(responses,12) == 2
        minor = responses[0][0]*responses[1][1]-responses[0][1]*responses[1][0]
        expected = (Fraction(-9450662321992992282378240000000,199510387)
                    if sign == "plus" else Fraction(67192693560134118156533760000000,571372679))
        assert minor == expected
        branches[sign] = {
            "post_h6_source_dimension":22,
            "h8_five_row_rank":5,
            "certified_post_h8_dimension":17,
            "h10_isolating_subspace_dimension":12,
            "five_inherited_h10_coordinate_projection_rank":5,
            "h10_two_row_rank_on_post_h8_plane":2,
            "joint_h8_h10_selected_row_rank_on_post_h6_plane":7,
            "necessary_remaining_dimension":15,
            "isolated_first_two_witness_minor":str(minor),
            "isolated_first_two_witness_source_vectors":[[str(x) for x in isolated[0]],
                                                       [str(x) for x in isolated[1]]],
        }
    receipt = {
        "schema":"p06-grade10-h8-h10-joint-source-guided-necessary-v1",
        "passed":True,
        "status":"producer_pending_independent_audit",
        "scope":"Exact joint selected-row necessary rank on complete strict regular-G4 grade10 nonnull C_sigma source kernel at common A'. Independently sealed h8 five-row correction-clean rank5 leaves 17D. A 12D source-guided subspace kills h6 and primitive h10 channels, retains rank5 inherited h10 coordinates, and shows rank2 on two independently correction-clean h10 rows. Thus selected h8+h10 rows impose joint rank7 on the post-h6 22D source plane, leaving at most15D. Full h10 row matrices and explicit 15D basis remain open; no grade10 exclusion, mixed-grade or off-shell claim.",
        "h8_selected_rows":h8["selected_rows"],
        "h10_selected_rows":h10["selected_rows"],
        "complete_h9_ambient_correction":"N9+sN7+s^2N5+s^3N3+s^4N1",
        "branches":branches,
        "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
