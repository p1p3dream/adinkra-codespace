#!/usr/bin/env python3
"""Rebuild the first affected grade-ten necessary source kernel with two rotors."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
POST = P06 / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json"
POST_AUDIT = P06 / "actual-image-curvature-fourform-grade10-post-h4-producer-independent-audit-v1.json"
RAW = P06 / "actual-image-curvature-fourform-grade10-h6-three-row-two-rotor-independent-v2.json"
LOWER = P06 / "actual-image-curvature-fourform-grade10-h6-lower-n3-n1-independent-binder-v1.json"
N5 = [P06 / f"actual-image-curvature-fourform-grade10-h6-n5-{which}-full-independent-audit-v1.json"
      for which in ("first", "second", "third")]
CONTROL = P06 / "actual-image-curvature-fourform-grade10-h6-n5-unrestricted-controls-independent-v1.json"
OLD = P06 / "actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json"
INDICES = [4, 5, 6, 7, 22, 23, 32]
ROWS = [[54817, 26898], [6169, 5739], [46241, 27058]]


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    paths = [POST, POST_AUDIT, RAW, LOWER, *N5, CONTROL, OLD]
    post, post_audit, raw, lower, *rest = [json.loads(path.read_text()) for path in paths]
    n5, control, old = rest[:3], rest[3], rest[4]
    assert all(x["passed"] for x in (post, post_audit, raw, lower, *n5, control, old))
    assert raw["selected_rows"] == lower["literal_rows"] == ROWS
    assert raw["h6_source_indices"] == INDICES
    assert lower["all_three_lower_rows_zero"]
    assert all(x["passed"] and sum(item["raw_target_weight_columns"] for item in x["entries"]) == 186679
               and all(item["all_rows_zero"] for item in x["entries"]) for x in n5)
    assert control["passed"]
    matrix = [[Fraction(x) for x in row] for row in raw["corrected_three_by_seven_raw_matrix"]]
    assert len(matrix) == 3 and all(len(row) == 7 for row in matrix)
    assert matrix[0][:4] == [27682406400, -3321077760, -177124147200, 26276659200]
    branches = {}
    for sign in ("plus", "minus"):
        parent = [[Fraction(x) for x in row] for row in post["branches"][sign]["post_h4_basis"]]
        assert len(parent) == 25 and rank(parent, 38) == 25
        selected = [[sum(source[k] * vector[INDICES[k]] for k in range(7))
                     for vector in parent] for source in matrix]
        assert rank(selected, 25) == raw["branches"][sign]["raw_rank_on_post_h4_25"] == 3
        local_kernel = nullspace(selected, 25)
        assert len(local_kernel) == 22 and rank(local_kernel, 25) == 22
        full = [[sum(coord[j] * parent[j][k] for j in range(25)) for k in range(38)]
                for coord in local_kernel]
        assert rank(full, 38) == 22
        assert all(sum(source[k] * vector[INDICES[k]] for k in range(7)) == 0
                   for source in matrix for vector in full)
        stale = [[Fraction(x) for x in row] for row in old["branches"][sign]["remaining_source_basis"]]
        assert len(stale) == 22
        stale_new_first = [sum(matrix[0][k] * vector[INDICES[k]] for k in range(7))
                           for vector in stale]
        assert any(stale_new_first)
        branches[sign] = {
            "certified_post_h4_dimension": 25,
            "corrected_three_row_rank": 3,
            "necessary_dimension_after_corrected_h6_rows": 22,
            "corrected_full38_source_basis": [[str(x) for x in vector] for vector in full],
            "stale_old_h6_basis_has_nonzero_corrected_first_row": True,
        }
    result = {
        "schema": "p06-grade10-h6-corrected-three-row-necessary-binder-v1",
        "passed": True,
        "literal_rows": ROWS,
        "source_indices": INDICES,
        "ambient_h5_complete_raw_columns_per_row": 211799,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Corrected two-rotor three-row h6 target matrix on the certified post-h4 25-dimensional constrained source. Complete same-row ambient h5=N5+sN3+s²N1 raw corrections and unrestricted N5 controls are independently bound. Exact necessary kernel dimension22 in each sign branch. The prior 22-dimensional basis is different and all downstream selected gates require re-projection; no grade-ten family verdict follows.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
