#!/usr/bin/env python3
"""Independent rational audit of the grade10 h10 isolating-subspace gate."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = {
    "producer": "actual-image-curvature-fourform-grade10-h10-two-row-source-guided-necessary-v1.json",
    "h8": "actual-image-curvature-fourform-grade10-h8-three-row-necessary-binder-v1.json",
    "h8_ind": "actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json",
    "manifest": "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
    "heights": "actual-image-curvature-fourform-grade10-height-formula-v3.json",
    "geometric": "actual-image-curvature-fourform-grade14-h8-geometric-selected-row-replay.json",
    "extra": "actual-image-curvature-fourform-grade14-h8-q1extra-forward-dual-crosscheck.json",
    "copies": "actual-image-curvature-fourform-grade14-q1-theta16-00100-copies.json",
    "correction": "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json",
}
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-source-guided-independent-audit-v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref(rows: list[list[Q]], width: int):
    a = [r[:] for r in rows]
    pivots = []
    lead = 0
    for col in range(width):
        pivot = next((i for i in range(lead, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[lead], a[pivot] = a[pivot], a[lead]
        v = a[lead][col]
        a[lead] = [z / v for z in a[lead]]
        for i in range(len(a)):
            if i != lead and a[i][col]:
                v = a[i][col]
                a[i] = [x - v * y for x, y in zip(a[i], a[lead])]
        pivots.append(col)
        lead += 1
        if lead == len(a):
            break
    return a[:lead], pivots


def kernel(rows: list[list[Q]], width: int):
    reduced, pivots = rref(rows, width)
    free = [i for i in range(width) if i not in pivots]
    return [[Q(1) if j == i else -reduced[pivots.index(j)][i] if j in pivots else Q(0)
             for j in range(width)] for i in free]


def main():
    paths = {k: BASE / name for k, name in FILES.items()}
    docs = {k: json.loads(path.read_text()) for k, path in paths.items()}
    assert all(x.get("passed") for x in docs.values())
    p, h8, manifest = docs["producer"], docs["h8"], docs["manifest"]
    assert len(manifest["ordered_columns"]) == 38
    # Derive the candidate heights afresh from the source records. At fixed N,
    # diagonal boost order is unique, and the next N+2 block raises h by four.
    candidates = {2: [], 6: [], 10: []}
    for i, rec in enumerate(manifest["ordered_columns"]):
        q, d, s = rec["q"], rec["formal_degree"], rec["s_power"]
        values = [(n + 2 * k, n, k) for n in range(17)
                  for k in [(q - 1 + n - d // 2) // 2]
                  if d % 2 == 0 and (q - 1 + n - d // 2) % 2 == 0 and k >= s]
        assert values
        h, _, _ = min(values)
        assert h == rec["first_height"]
        if h in candidates:
            candidates[h].append(i)
        else:
            assert h not in (10 - 4 * j for j in range(1, 3))
    assert candidates == {2: [19, 20, 21, 31],
                          6: [4, 5, 6, 7, 22, 23, 32],
                          10: [0, 8, 9, 24, 33, 36]}
    assert docs["heights"]["multiplicity_by_corrected_generic_first_height"] == {
        "0": 1, "2": 4, "4": 11, "6": 7, "8": 9, "10": 6}
    first = [8, 9, 24, 33, 36]
    assert docs["copies"]["geometric_equals_factor_times_copy2"] == 8
    rows = [(2452, 1641), (27031, 5739)]
    geom = { (x["input"], x["output"]): x["four_geometric_values"]
             for x in docs["geometric"]["rows"] }
    extra = { (x["input"], x["output"]): x["actual"]
              for x in docs["extra"]["rows"] }
    target = []
    for row in rows:
        g, e = geom[row], extra[row]
        target.append([Q(e), Q(g[0], 8), *map(Q, g[1:])])
    assert [[str(x) for x in row] for row in target] == json.loads(
        (BASE / "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json").read_text()
    )["two_by_five_inherited_raw_target_matrix"]
    correction = docs["correction"]
    assert correction["N9_raw_target_weight_columns_each_row"] == 477743
    assert len(correction["independent_n9_sha256"]) == 2
    for relative, expected in correction["independent_n9_sha256"].items():
        assert sha(ROOT / relative) == expected
        x = json.loads((ROOT / relative).read_text())
        assert x["passed"]
    result = {}
    for sign in ("plus", "minus"):
        basis = [[Q(z) for z in v] for v in h8["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 19 and len(rref(basis, 38)[1]) == 19
        assert all(not v[i] for v in basis for i in candidates[2])
        constraints = [[v[i] for v in basis] for i in [*candidates[6], 0]]
        assert len(rref(constraints, 19)[1]) == 5
        coefficients = kernel(constraints, 19)
        assert len(coefficients) == 14
        isolated = [[sum(c[j] * basis[j][i] for j in range(19)) for i in range(38)]
                    for c in coefficients]
        assert len(rref(isolated, 38)[1]) == 14
        assert all(not v[i] for v in isolated for i in [*candidates[2], *candidates[6], 0])
        coords = [[v[i] for i in first] for v in isolated]
        assert len(rref(coords, 5)[1]) == 5
        response = [[sum(a * b for a, b in zip(t, c)) for c in coords] for t in target]
        assert len(rref(response, 14)[1]) == 2
        det = response[0][0] * response[1][1] - response[0][1] * response[1][0]
        assert str(det) == p["branches"][sign]["first_two_witness_minor"]
        assert [[str(x) for x in row[:2]] for row in response] == p["branches"][sign]["first_two_witness_target_response_matrix"]
        result[sign] = {"residual_dimension": 19, "isolated_dimension": 14,
                        "inherited_coordinate_rank": 5, "selected_response_rank": 2,
                        "first_minor": str(det), "necessary_dimension_at_most": 17}
    report = {"schema": "p06-grade10-h10-source-guided-independent-audit-v1",
              "passed": True, "selected_rows": [list(x) for x in rows], "branches": result,
              "candidate_indices_by_first_height": {str(k): v for k, v in candidates.items()},
              "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths.values()},
              "scope": "Independent complete source-height enumeration and rational isolating-subspace rank replay for two h10 rows on the certified 19D post-h8 plane. Inherited normalized source rows and independently audited same-row h9 ambient correction zeros give a necessary 19-to-at-most-17 bound. Does not certify two additional h8 rows, full h10 target, or full selector."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
