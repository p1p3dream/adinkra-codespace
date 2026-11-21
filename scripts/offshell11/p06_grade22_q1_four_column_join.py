#!/usr/bin/env python3
"""Exact bounded grade22 four-column constrained source and image join."""
from __future__ import annotations

import json
from pathlib import Path

from p06_grade20_q1_five_column_join import ROOT, BASE, sha, sparse, det3


OLD = BASE / "curvature-fourform-longitudinal-stream-v1"
NEW = BASE / "curvature-fourform-grade22-q1-longitudinal-stream-v1"
SOURCE = BASE / "actual-image-curvature-fourform-grade22-q1-longitudinal-source.json"
OUT = BASE / "actual-image-curvature-fourform-grade22-q1-four-column-join.json"
NAMES = ("q0-theta26", "q1-theta28", "q2-theta30", "q1-theta24")
GRADES = (6, 4, 2, 8)
KERNEL = (10, -24, -154, 3)


def linear(columns, op, coeffs):
    keys = set().union(*(set(c[op]) for c in columns))
    return {cell: value for cell in keys
            if (value := sum(coeffs[i] * columns[i][op].get(cell, 0) for i in range(4)))}


def main() -> None:
    source = json.loads(SOURCE.read_text())
    assert source["passed"] and source["payload_sha256"] == "61c7dd083e68df9aa3d84fe0af573944dbc09076d0824bdd3db69ecc7b2357ee"
    bindings = {str(SOURCE.relative_to(ROOT)): sha(SOURCE)}
    columns = []
    for i, (name, grade) in enumerate(zip(NAMES, GRADES)):
        run = OLD if i < 3 else NEW
        path = run / f"{name}.bin"
        report = run / f"{name}.json"
        data = json.loads(report.read_text())
        assert data["passed"] and data["source_grade"] == grade
        assert data["matrix_cells"] == data["matrix_checks"] == 1639960
        columns.append(sparse(path, grade))
        bindings[str(path.relative_to(ROOT))] = sha(path)
        bindings[str(report.relative_to(ROOT))] = sha(report)
    for mode in ("replay", "memcheck", "synccheck"):
        for ext in ("bin", "json"):
            path = NEW / f"q1-theta24-{mode}.{ext}"
            assert sha(path) == sha(NEW / f"q1-theta24.{ext}")
            bindings[str(path.relative_to(ROOT))] = sha(path)
    for mode in ("memcheck", "synccheck"):
        path = NEW / f"q1-theta24-{mode}.log"
        assert "ERROR SUMMARY: 0 errors" in path.read_text()
        bindings[str(path.relative_to(ROOT))] = sha(path)
    results = {}
    for branch, op in (("C_plus", 1), ("C_minus", 2)):
        rows = ((op, 740788), (3, 13884), (3, 16139))
        matrix = [[c[operator].get(cell, 0) for c in columns] for operator, cell in rows]
        minor = det3([row[:3] for row in matrix])
        assert minor == (-11578858536960000 if op == 1 else 11578858536960000)
        assert all(sum(row[i] * KERNEL[i] for i in range(4)) == 0 for row in matrix)
        support = {}
        for operator in (op, 3):
            assert not linear(columns, operator, KERNEL)
            support["M_sigma" if operator == op else "N_old"] = len(set().union(*(set(c[operator]) for c in columns)))
        results[branch] = {"rank": 3, "nullity": 1, "separating_rows": [[a, b] for a, b in rows],
                           "matrix": matrix, "minor": minor,
                           "all_row_support_checked": support,
                           "primitive_integer_kernel": list(KERNEL)}
    image = linear(columns, 0, KERNEL)
    assert len(image) == 548 and image[77186] == -1140480
    receipt = {
        "schema": "p06-grade22-q1-four-column-join-v1",
        "passed": True,
        "ordered_columns": list(NAMES),
        "branches": results,
        "Fhat_support": len(image),
        "Fhat_first_canary": [77186, image[77186]],
        "globality": "Within these four polynomial equivariant maps of common grade22, nonnull Spin10 highest tests and polynomial density extend exact source constraints globally. The nonzero Fhat highest extends to a generic-nonnull 120 image.",
        "scope": "Four-channel source/image result only. The full nine-channel grade22 regular-relation inventory and physical-null selector remain open.",
        "input_sha256": bindings,
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
