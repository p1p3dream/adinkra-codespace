#!/usr/bin/env python3
"""Exact raw h12 image-factor row on the corrected full21 selected11 map."""

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import dot, nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
INPUT0 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
INPUT1 = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    a, b, image = [json.loads(path.read_text()) for path in (INPUT0, INPUT1, IMAGE)]
    assert all(x["passed"] for x in (a, b, image))
    branches = {}
    for sign in ("plus", "minus"):
        output_states = a["branches"][sign]["complete_input0_h12_pivot_outputs"]
        assert output_states == [296, 386, 872, 920, 962, 1976, 2018, 32771]
        target = [[Fraction(x) for x in row] for row in
                  a["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        target.append([Fraction(x) for x in b["branches"][sign]["projected_row_on_selected11"]])
        witness = [[Fraction(x) for x in row] for row in
                   image["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(target, 11) == 9 and rank(witness, 11) == 3
        relation = nullspace(list(zip(*(target + [[-x for x in row] for row in witness]))), 12)
        assert len(relation) == 1
        relation = relation[0]
        scale = math.lcm(*(value.denominator for value in relation))
        integer = [int(value * scale) for value in relation]
        divisor = math.gcd(*integer)
        integer = [value // divisor for value in integer]
        weights, image_weights = integer[:9], integer[9:]
        assert weights[-1] != 0
        row = [sum(weights[i] * target[i][j] for i in range(9)) for j in range(11)]
        assert any(row) and row == [sum(image_weights[i] * witness[i][j] for i in range(3))
                                       for j in range(11)]
        kernel = nullspace([row], 11)
        image_rank = rank([[dot(w, vector) for vector in kernel] for w in witness], 10)
        assert image_rank == 2
        branches[sign] = {
            "literal_input_output_rows": [[0, state] for state in output_states] + [[1, 282]],
            "primitive_integer_target_weights": weights,
            "primitive_integer_nonnull_fhat_witness_weights": image_weights,
            "selected11_source_row": [str(x) for x in row],
            "raw_rowspace_intersection_dimension": 1,
            "nonnull_fhat_rank_on_selected_row_kernel": image_rank,
        }
    report = {
        "schema": "p06-grade10-h12-selected11-corrected-image-factor-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (INPUT0, INPUT1, IMAGE)},
        "scope": "Exact raw-target linear algebra after complete all21 source projection. One primitive nine-literal-row combination factors through the normalized-nonnull Fhat image on selected11 in each sign branch, conditionally reducing image rank3 to2 if the complete h11 ambient correction image vanishes under this same weighted functional. No correction-zero or selector claim is made here. Output282 requires its complete seven-state PBW reverse, not a diagonal-only shortcut.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
