#!/usr/bin/env python3
"""Combine normalized h6 targets on three prior correction-clean rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import rref

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
Q2 = P06 / "actual-image-curvature-fourform-grade14-h6-q2-target-preflight.json"
GEO = P06 / "actual-image-curvature-fourform-grade14-h6-geometric-target-preflight.json"
PREV = P06 / "actual-image-curvature-fourform-grade14-h4-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h6-three-clean-target-rows.json"
ROWS = ((54817, 26898), (5864, 27070), (27031, 5739))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def main():
    q2 = json.loads(Q2.read_text())
    geo = json.loads(GEO.read_text())
    prev = json.loads(PREV.read_text())
    assert q2["passed"] and geo["passed"] and prev["passed"]
    names = [x["name"] for x in q2["entries"]] + [x["name"] for x in geo["entries"]]
    assert names == ["q2-theta18-00010", "q2-theta18-00010-copy1", "q2-theta18-10100",
                     "q4-theta22-00010", "q6-theta26-00010", "q8-theta30-00010"]
    matrix = []
    for i, (inp, out) in enumerate(ROWS):
        row = []
        for source in q2["entries"] + geo["entries"]:
            cell = source["rows"][i]
            assert (cell["input"], cell["output"]) == (inp, out)
            row.append(cell["value"])
        matrix.append(row)
    assert len(rref(matrix, 6)[0]) == 3
    q2_det = determinant([row[:3] for row in matrix])
    assert q2_det == -14729107269988873823846400000
    indices = [1, 9, 10]
    source_ranks = {}
    for branch in ("plus", "minus"):
        basis = prev["branches"][branch]["remaining_source_basis"]
        assert len(basis) == 8
        projection = [[v[i] for v in basis] for i in indices]
        source_ranks[branch] = len(rref(projection, 8)[0])
        assert source_ranks[branch] == 3
    receipt = {"schema": "p06-grade14-h6-three-clean-target-rows-v1", "passed": True,
               "source_columns": names, "selected_rows": [{"input": inp, "output": out, "values": row}
                                                         for (inp, out), row in zip(ROWS, matrix)],
               "q2_three_by_three_determinant": q2_det,
               "h4_survivor_projection_onto_q2_coordinates_rank": source_ranks,
               "correction_status": "N3 and N1 were audited zero on these three rows. Ambient N5 is open and must be fully screened before any h6 selector elimination.",
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (Q2, GEO, PREV)},
               "scope": "Exact raw rank-three h6 target on three previously N3/N1-clean rows. No N5 or selector inference."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
