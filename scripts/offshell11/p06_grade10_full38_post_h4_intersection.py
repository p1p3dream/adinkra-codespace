#!/usr/bin/env python3
"""Exact intersection of the grade-ten nonnull kernel with selected gates."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
INPUTS = [
    BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
    BASE / "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json",
    BASE / "actual-image-curvature-fourform-grade10-h0-exact-height-rebound-gate-v2.json",
    BASE / "actual-image-curvature-fourform-grade10-h2-complete-four-source-necessary-gate-v2.json",
    BASE / "actual-image-curvature-fourform-grade10-h4-five-row-necessary-gate.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref(rows, ncol):
    a = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    k = 0
    for col in range(ncol):
        hit = next((i for i in range(k, len(a)) if a[i][col]), None)
        if hit is None:
            continue
        a[k], a[hit] = a[hit], a[k]
        den = a[k][col]
        a[k] = [x / den for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[k])]
        pivots.append(col)
        k += 1
        if k == len(a):
            break
    return a, pivots


def nullspace(rows, ncol):
    reduced, pivots = rref(rows, ncol)
    free = [j for j in range(ncol) if j not in pivots]
    basis = []
    for j in free:
        v = [Fraction(0)] * ncol
        v[j] = Fraction(1)
        for i, p in enumerate(pivots):
            v[p] = -reduced[i][j]
        basis.append(v)
    return basis


def rank(rows, ncol):
    return len(rref(rows, ncol)[1])


def main():
    src, ind, h0, h2, h4 = [json.loads(p.read_text()) for p in INPUTS]
    assert src["passed"] and ind["passed"] and h0["passed"] and h2["passed"] and h4["passed"]
    names = src["ordered_columns"]
    assert len(names) == 38
    killed = [25, 19, 20, 21, 31]
    assert [names[i] for i in killed] == [
        "q6-theta22-40010-s0-copy1",
        "q5-theta20-30010-s0-copy1",
        "q5-theta20-30010-s0-copy2",
        "q5-theta20-40100-s0-copy1",
        "q7-theta24-30010-s1-copy1",
    ]
    h4_names = h4["actual_h4_source_names"]
    assert len(h4_names) == 11
    h4_indices = [10, 11, 12, 13, 14, 15, 26, 27, 28, 29, 34]
    gate_rows = []
    for i in killed:
        row = [0] * 38
        row[i] = 1
        gate_rows.append(row)
    for record in h4["selected_rows"]:
        vals = record["eleven_source_target_values"]
        assert len(vals) == 11
        row = [0] * 38
        for i, value in zip(h4_indices, vals):
            row[i] = value
        gate_rows.append(row)
    assert rank(gate_rows, 38) == 10
    h6_indices = [4, 5, 6, 7, 22, 23, 32]
    result = {}
    for sign in ("plus", "minus"):
        B = src["branches"][sign]["C_integer_kernel_basis"]
        assert len(B) == 35 and all(len(v) == 38 for v in B)
        assert rank(B, 38) == 35
        M = [[sum(gate_rows[i][k] * B[j][k] for k in range(38)) for j in range(35)] for i in range(10)]
        assert rank(M, 35) == 10
        coeff_null = nullspace(M, 35)
        assert len(coeff_null) == 25
        R = [[sum(v[j] * B[j][i] for j in range(35)) for i in range(38)] for v in coeff_null]
        assert len(R) == 25 and rank(R, 38) == 25
        assert all(sum(g[k] * v[k] for k in range(38)) == 0 for g in gate_rows for v in R)
        H6 = [[v[i] for i in h6_indices] for v in R]
        assert rank(H6, 7) == 7
        result[sign] = {
            "C_kernel_dimension": 35,
            "selected_gate_rank_on_C_kernel": 10,
            "post_h4_intersection_dimension": 25,
            "h6_seven_coordinate_projection_rank": 7,
            "h6_seven_coordinate_indices": h6_indices,
            "h6_seven_coordinate_names": [names[i] for i in h6_indices],
            "post_h4_basis": [[str(x) for x in v] for v in R],
        }
    receipt = {
        "schema": "p06-grade10-full38-post-h4-intersection-v1",
        "passed": True,
        "scope": "Exact intersection of complete nonnull C_sigma kernel with independently sealed selected h0/h2/h4 necessary rows. No h6 target or correction conclusion.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in INPUTS},
        "gate_coordinate_indices": killed,
        "h4_selected_rows": [[r["input"], r["output"]] for r in h4["selected_rows"]],
        "branches": result,
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
