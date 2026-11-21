#!/usr/bin/env python3
"""Bind corrected h6 extra row and five correction-clean h8 rows on new22."""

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
    "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h6-row0-578-dressed-three-v1.json",
    "actual-image-curvature-fourform-grade10-h6-row0-578-dressed-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-n1-ambient-rank-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-n3-ambient-rank-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-n5-ambient-rank-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-n1-ambient-independent-v2.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-n3-ambient-independent-v2.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-n5-ambient-independent-v3.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-controls-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-independent-v1.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json"
H6_INDICES = [4, 5, 6, 7, 22, 23, 32]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = [BASE / name for name in NAMES]
    data = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in data)
    h6, h6_ind, primitive, dressed, dressed_ind = data[:5]
    nprod = data[5:8]
    nind = data[8:11]
    controls, h8, h8_ind = data[11:]
    assert h6_ind["producer_sha256"] == sha(paths[0])
    assert h8_ind["input_sha256"][str(paths[12].relative_to(ROOT))] == sha(paths[12])
    assert dressed_ind["input_sha256"][str(paths[3].relative_to(ROOT))] == sha(paths[3])
    assert dressed["literal_row"] == [0, 578]
    assert dressed["source_indices"] == [22, 23, 32]
    primitive_values = [int(row["two_rotor_raw_target_value"]) for row in primitive["rows"]]
    row7 = primitive_values + dressed["raw_target_values"]
    assert primitive_values == [324403200, -72483840, 3690086400, -3811737600]
    assert dressed["raw_target_values"] == [-12080640, -158822400, 12080640]
    for degree, prod, ind in zip((1, 3, 5), nprod, nind):
        assert prod["radical_degree"] == degree and prod["passed"]
        assert ind["passed"]
        assert [0, 578] in prod["literal_rows"]
        assert prod["complete_ambient_response_rank_on_nine_rows"] == 0
    assert controls["passed"]
    assert h8["selected_rows"] == [[54817, 26898], [27031, 5739], [2452, 1641],
                                    [5864, 10390], [5864, 27070]]
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in v] for v in h6["branches"][sign]["corrected_full38_source_basis"]]
        assert len(basis) == 22 and rank(basis, 38) == 22
        h6_row = [sum(row7[k] * v[H6_INDICES[k]] for k in range(7)) for v in basis]
        h8_rows = [[sum(row[k] * v[h8["nine_source_indices"][k]] for k in range(9))
                    for v in basis] for row in h8["nine_source_raw_target_matrix"]]
        assert rank(h8_rows, 22) == 5
        assert rank([h6_row] + h8_rows, 22) == 6
        kernel = nullspace([h6_row] + h8_rows, 22)
        remaining = [[sum(c[j] * basis[j][i] for j in range(22)) for i in range(38)]
                     for c in kernel]
        assert len(remaining) == rank(remaining, 38) == 16
        assert all(sum(h6_row[j] * c[j] for j in range(22)) == 0 for c in kernel)
        branches[sign] = {
            "certified_corrected_post_h6_dimension": 22,
            "extra_h6_row_rank": 1,
            "five_h8_row_rank": 5,
            "joint_six_row_rank": 6,
            "necessary_remaining_dimension": 16,
            "corrected_full38_source_basis": [[str(x) for x in v] for v in remaining],
        }
    result = {
        "schema": "p06-grade10-h6-h8-corrected-joint-six-row-binder-v1",
        "passed": True,
        "scope": "On independently corrected post-h6 22D source basis, full-PBW h6 row0-to-578 with complete same-row h5 ambient zero and five independently correction-clean h8 rows have joint rank6, leaving a new necessary 16D source basis in both signs. Old selected17/8/2 bases are not reused. No later selector or family verdict.",
        "h6_literal_row": [0, 578],
        "h6_source_indices": H6_INDICES,
        "h6_raw_source_row": row7,
        "h8_literal_rows": h8["selected_rows"],
        "ambient_h5_raw_columns_per_row": {"N1": 636, "N3": 24484, "N5": 186679},
        "ambient_h7_raw_columns_per_row": h8["raw_columns_per_row"],
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
