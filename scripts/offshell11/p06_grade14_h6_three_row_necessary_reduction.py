#!/usr/bin/env python3
"""Bind complete ambient h5 zero rows to the grade-14 h6 rank-three target."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace, primitive, rref

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
FULL = P06 / "actual-image-curvature-fourform-grade14-full20-rank.json"
PREV = P06 / "actual-image-curvature-fourform-grade14-h4-necessary-reduction.json"
TARGET = P06 / "actual-image-curvature-fourform-grade14-h6-three-clean-target-rows.json"
N5 = [P06 / f"actual-image-selector-grade14-h6-n5-indexed-row{i}.json" for i in (2, 3, 4)]
N5_CONTROL = [P06 / f"actual-image-selector-grade14-h6-n5-native-positive-control-row{i}.json" for i in (2, 3, 4)]
N5_WEDGE = P06 / "actual-image-selector-n5-radial-wedge-independent-audit.json"
N5_CHAR = P06 / "actual-image-selector-grade14-h6-n5-weight-character.json"
N3 = [P06 / f"actual-image-selector-grade18-h4-n3-{label}-row-shortcut.json"
      for label in ("first", "second", "third")]
N1 = P06 / "actual-image-selector-grade18-h4-n1-weight-row-shortcut.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h6-three-row-necessary-reduction.json"
COUNTS_N5 = (9560, 18681, 18681, 35808, 103949)
COUNTS_N3 = (1197, 2447, 2447, 4791, 13602)
ROWS = ((54817, 26898), (5864, 27070), (27031, 5739))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_raw(receipt, inp, out, counts):
    entries = [x for x in receipt["entries"] if x["unit_input"] == inp and x["unit_output"] == out
               and "sector" in x]
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in entries] == list(counts)
    assert all(x["first_nonzero_raw_weight_basis"] is None for x in entries)


def main():
    paths = [FULL, PREV, TARGET, *N5, *N5_CONTROL, N5_WEDGE, N5_CHAR, *N3, N1]
    data = {path.name: json.loads(path.read_text()) for path in paths}
    assert all(item["passed"] for item in data.values())
    full, prev, target = (data[path.name] for path in (FULL, PREV, TARGET))
    assert target["q2_three_by_three_determinant"] == -14729107269988873823846400000
    assert [(x["input"], x["output"]) for x in target["selected_rows"]] == list(ROWS)
    assert [x["raw_target_weight_columns"] for x in data[N5_CHAR.name]["sectors"]] == list(COUNTS_N5)
    for i, (inp, out) in enumerate(ROWS):
        check_raw(data[N5[i].name], inp, out, COUNTS_N5)
        check_raw(data[N3[i].name], inp, out, COUNTS_N3)
        n1_entries = [x for x in data[N1.name]["entries"] if x["unit_input"] == inp and x["unit_output"] == out and "sector" in x]
        assert len(n1_entries) == 5 and all(x["first_nonzero_raw_weight_basis"] is None for x in n1_entries)
        control = data[N5_CONTROL[i].name]
        assert control["unit_input_output"] == [inp, out]
        assert any(int(x) for x in control["exact_row"])
    names = full["ordered_columns"]
    indices = [names.index(name) for name in target["source_columns"]]
    assert indices == [1, 9, 10, 3, 5, 7]
    branches = {}
    for branch in ("plus", "minus"):
        basis = prev["branches"][branch]["remaining_source_basis"]
        assert len(basis) == 8
        restricted = [[sum(row["values"][j] * basis[t][indices[j]] for j in range(6))
                       for t in range(8)] for row in target["selected_rows"]]
        assert len(rref(restricted, 8)[0]) == 3
        coefficients = nullspace(restricted, 8)
        assert len(coefficients) == 5
        remaining = [primitive([sum(c[t] * basis[t][j] for t in range(8))
                                for j in range(20)]) for c in coefficients]
        assert len(rref(remaining, 20)[0]) == 5
        assert all(all(sum(row["values"][j] * v[indices[j]] for j in range(6)) == 0
                       for row in target["selected_rows"]) for v in remaining)
        branches[branch] = {"after_h4_dimension": 8, "selected_h6_row_rank": 3,
                            "necessary_remaining_dimension": 5,
                            "remaining_source_basis": remaining}
    receipt = {"schema": "p06-grade14-h6-three-row-necessary-reduction-v1", "passed": True,
               "common_parameter": "A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
               "target_type": "B highest84 has doubled weight (2,2,2,0); formal radical r0 highest16 has (1,1,1,1). Their sum (3,3,3,1) is the unique highest768 in 84 tensor 16; equivariant T, Fhat and right Q preserve this target type.",
               "selector_height": "At h6 the complete regular correction h5 is N5+s*N3+s²*N1. All three selected rows vanish on each complete raw target-weight correction basis, independent of C_sigma and integral liftability.",
               "q2_target_minor": target["q2_three_by_three_determinant"],
               "ambient_N5_raw_columns_per_selected_row": sum(COUNTS_N5),
               "branches": branches,
               "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
               "scope": "Necessary grade14 strict regular-G4 selector reduction on three selected h6 rows, from eight source dimensions to five in both sign branches. The h6 target equations couple q2 and geometric coordinates; no individual source coordinate is forced zero. Other h6 rows, h8+, mixed grades, image-only descent, singular/pole lifts and off-shell existence remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
