#!/usr/bin/env python3
"""Second input-zero h6 row on corrected post-h8 necessary16 source plane."""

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
    "actual-image-curvature-fourform-grade10-h6-q3-four-input0-allcharge-v2.json",
    "actual-image-curvature-fourform-grade10-h6-input0-dressed-three-allcharge-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-with872-n1-ambient-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-with872-n3-ambient-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-with872-n5-ambient-v1.json",
    "actual-image-curvature-fourform-grade10-h6-nine-row-with872-controls-v1.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h6-row0-872-corrected16-preflight-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = [BASE / name for name in NAMES]
    base, base_ind, primitive, dressed, n1, n3, n5, controls = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (base, base_ind, primitive, dressed, n1, n3, n5, controls))
    assert base_ind["producer_sha256"] == sha(paths[0])
    primitive_values = [dict(channel["full_fhat_outputs"]).get(872, 0)
                        for channel in primitive["source_channels"]]
    dressed_values = next(row[1:] for row in dressed["output_rows"] if row[0] == 872)
    row7 = primitive_values + dressed_values
    assert row7 == [0, 0, 0, 0, 3294720, -26357760, -6589440]
    for degree, receipt in ((1, n1), (3, n3), (5, n5)):
        assert receipt["radical_degree"] == degree
        assert [0, 872] in receipt["literal_rows"]
        assert receipt["complete_ambient_response_rank_on_nine_rows"] == 0
    for entry in controls["controls"]:
        assert any(Fraction(value) for value in entry["nine_literal_row_values"][1])
    indices = [4, 5, 6, 7, 22, 23, 32]
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector]
                 for vector in base["branches"][sign]["corrected_full38_source_basis"]]
        assert len(basis) == rank(basis, 38) == 16
        projected = [sum(row7[k] * vector[indices[k]] for k in range(7)) for vector in basis]
        assert rank([projected], 16) == 1
        kernel = nullspace([projected], 16)
        remaining = [[sum(coeff[j] * basis[j][i] for j in range(16)) for i in range(38)]
                     for coeff in kernel]
        assert len(remaining) == rank(remaining, 38) == 15
        branches[sign] = {"corrected_start_dimension": 16,
                          "row_rank": 1, "necessary_remaining_dimension_if_audited": 15,
                          "conditional_full38_source_basis": [[str(x) for x in vector] for vector in remaining]}
    result = {
        "schema": "p06-grade10-h6-row0-872-corrected16-preflight-v1",
        "passed": True,
        "scope": "Producer-only: second literal h6 row0-to872 is independent of the six previously certified corrected h6+h8 rows on their 16D necessary kernel. Complete same-row h5 N1/N3/N5 producer scans are zero and unrestricted W1/W3/W5 controls are nonzero. Independent direct seven-source row and full raw-column ambient replay remain required before promoting a necessary 16-to-15 gate.",
        "literal_row": [0, 872],
        "source_indices": indices,
        "full_seven_source_row": row7,
        "complete_h5_raw_columns": {"N1": 636, "N3": 24484, "N5": 186679},
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
