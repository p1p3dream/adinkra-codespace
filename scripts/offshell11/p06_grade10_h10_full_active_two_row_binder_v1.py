#!/usr/bin/env python3
"""Complete selected h10 rows on the certified grade-ten h8 residual."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = [
    "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h10-q3-four-source-dual-v1.json",
    "actual-image-curvature-fourform-grade10-h10-q1-pair-dual-v1.json",
    "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    src, h8, inherited, q3, q1, ambient = [json.loads((BASE / name).read_text()) for name in FILES]
    assert all(item["passed"] for item in (src, h8, inherited, q3, q1, ambient))
    indices = [0, 4, 5, 6, 7] + inherited["inherited_g10_source_indices"]
    assert indices == [0, 4, 5, 6, 7, 8, 9, 24, 33, 36]
    rows = []
    for row_index, (inp, out) in enumerate(((2452, 1641), (27031, 5739))):
        assert (q3["rows"][row_index]["input"], q3["rows"][row_index]["output"]) == (inp, out)
        assert (q1["rows"][row_index]["input"], q1["rows"][row_index]["output"]) == (inp, out)
        row = [0] * 38
        row[0] = int(q1["rows"][row_index]["source_value"])
        for index, value in zip((4, 5, 6, 7), q3["rows"][row_index]["source_values"].values()):
            row[index] = value
        for index, value in zip(inherited["inherited_g10_source_indices"],
                                inherited["two_by_five_inherited_raw_target_matrix"][row_index]):
            row[index] = int(value)
        rows.append({"input": inp, "output": out, "full38_target_row": row})
    branches = {}
    for sign in ("plus", "minus"):
        h8_basis = [[Fraction(x) for x in vector] for vector in h8["branches"][sign]["remaining_source_basis"]]
        assert len(h8_basis) == 17 and rank(h8_basis, 38) == 17
        assert all(all(vector[i] == 0 for vector in h8_basis) for i in
                   (19, 20, 21, 22, 23, 31, 32))
        active_on_h8 = [i for i in indices if any(vector[i] for vector in h8_basis)]
        assert active_on_h8 == indices
        response = [[sum(row["full38_target_row"][i] * vector[i] for i in range(38))
                     for vector in h8_basis] for row in rows]
        assert rank(response, 17) == 2
        coefficient_kernel = nullspace(response, 17)
        survivor = [[sum(c[j] * h8_basis[j][i] for j in range(17)) for i in range(38)]
                    for c in coefficient_kernel]
        assert len(survivor) == 15 and rank(survivor, 38) == 15
        fhat = [[sum(Fraction(w["row"][i]) * vector[i] for i in range(38))
                 for vector in survivor] for w in src["branches"][sign]["image_witnesses"]]
        assert rank(fhat, 15) == 3
        branches[sign] = {
            "post_h8_dimension": 17,
            "complete_selected_h10_two_row_rank": 2,
            "selected_h10_source_survivor_dimension": 15,
            "nonnull_longitudinal_Fhat_rank_on_survivor": 3,
            "remaining_source_basis": [[str(x) for x in vector] for vector in survivor],
        }
    receipt = {
        "schema": "p06-grade10-h10-full-active-two-row-binder-v1",
        "passed": True,
        "active_h10_indices_on_h8_residual": indices,
        "selected_rows": rows,
        "branches": branches,
        "input_sha256": {str((BASE / name).relative_to(ROOT)): sha(BASE / name) for name in FILES},
        "scope": "Complete selected two literal h10 rows on the certified h8 residual17, including all ten nonzero active source coordinates. Exact 17-to-15 necessary source reduction and rank-three normalized nonnull image persistence in both branches. Same-row complete h9 ambient correction is inherited from the independent grade-fourteen gate. This does not certify full h10 output or complete grade-ten selector exclusion.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
