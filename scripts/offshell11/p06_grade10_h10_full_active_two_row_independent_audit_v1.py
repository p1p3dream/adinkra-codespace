#!/usr/bin/env python3
"""Exact independent binding of the complete selected h10 two-row reduction."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = {
    "producer": "actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json",
    "h8": "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
    "q1": "actual-image-curvature-fourform-grade10-h10-q1-pair-dual-v1.json",
    "q1_cross": "actual-image-curvature-fourform-grade10-h10-q1-two-stage-crosscheck-v1.json",
    "q3": "actual-image-curvature-fourform-grade10-h10-q3-four-source-dual-v1.json",
    "q3_cross": "actual-image-curvature-fourform-grade10-h10-q3-pair-crosscheck-v1.json",
    "dressed": "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    "image": "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
}
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-full-active-two-row-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    pivots = {}
    for row in rows:
        row = [Q(x) for x in row]
        for p, old in sorted(pivots.items()):
            if row[p]:
                a = row[p]
                row = [x - a * y for x, y in zip(row, old)]
        p = next((i for i, x in enumerate(row) if x), None)
        if p is not None:
            a = row[p]
            pivots[p] = [x / a for x in row]
    return len(pivots)


def dot(a, b):
    return sum(Q(x) * Q(y) for x, y in zip(a, b))


def main():
    assert not OUT.exists()
    obj = {name: json.loads((BASE / file).read_text()) for name, file in FILES.items()}
    assert all(x["passed"] for x in obj.values())
    P, H, Q1, Q1C, Q3, Q3C, D, I = (obj[k] for k in FILES)
    assert P["active_h10_indices_on_h8_residual"] == [0, 4, 5, 6, 7, 8, 9, 24, 33, 36]
    assert [r["input"] for r in P["selected_rows"]] == [2452, 27031]
    assert [r["output"] for r in P["selected_rows"]] == [1641, 5739]
    source = [r["full38_target_row"] for r in P["selected_rows"]]
    assert all(len(r) == 38 for r in source)
    for i, row in enumerate(Q1["rows"]):
        assert Q(row["numerator"]) / 2048 == Q(row["source_value"]) == source[i][0]
        assert Q(Q1C["rows"][i]["source_value"]) == Q(row["source_value"])
        assert Q(Q1C["rows"][i]["two_stage_numerator"]) == Q(row["numerator"])
    for e in Q3C["entries"]:
        i = 0 if e["input"] == 2452 else 1
        assert Q(e["numerator"]) / 512 == Q(e["source_value"]) == source[i][e["index"]]
    for i, row in enumerate(Q3["rows"]):
        assert [source[i][j] for j in (4, 5, 6, 7)] == list(row["source_values"].values())
    assert [Q(source[i][j]) for i in range(2) for j in D["inherited_g10_source_indices"]] == [
        Q(x) for row in D["two_by_five_inherited_raw_target_matrix"] for x in row
    ]
    result = {}
    for branch in ("plus", "minus"):
        h8basis = H["branches"][branch]["remaining_source_basis"]
        assert len(h8basis) == 17 and all(len(x) == 38 for x in h8basis)
        responses = [[dot(row, basis) for basis in h8basis] for row in source]
        assert rank(responses) == 2
        survivor = P["branches"][branch]["remaining_source_basis"]
        assert len(survivor) == 15 and all(len(x) == 38 for x in survivor)
        assert rank(survivor) == 15
        assert all(dot(row, basis) == 0 for row in source for basis in survivor)
        assert rank(h8basis + survivor) == 17
        image = I["branches"][branch]["image_witnesses"]
        assert [x["cell"] for x in image] == [77186, 84200, 892950]
        mat = [[dot(w["row"], basis) for basis in survivor] for w in image]
        assert rank(mat) == 3
        result[branch] = {"h8_dimension": 17, "selected_h10_rank": 2,
                          "h10_survivor_dimension": 15, "nonnull_image_witness_rank": 3,
                          "h10_response_first_three": [[str(x) for x in row[:3]] for row in responses]}
    report = {"schema": "p06-grade10-h10-full-active-two-row-independent-audit-v1",
              "passed": True, "branches": result,
              "bindings": {str((BASE / f).relative_to(ROOT)): sha(BASE / f) for f in FILES.values()},
              "scope": "Exact complete selected two-row h10 source rank and 17-to-15 necessary reduction, including q1/q3 dual crosschecks, inherited dressed rows, and rank-three normalized nonnull image witness on the survivor. This is not a full-output h10 or selector theorem."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
