#!/usr/bin/env python3
"""Exact all-row six-channel grade20 four-form C and Fhat join."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade20_q1_five_column_join import ROOT, BASE, OLD, NEW, NAMES, GRADES, sha, sparse, det3


RUN = BASE / "curvature-fourform-grade20-q3-20100-longitudinal-stream-v1"
SOURCE = BASE / "actual-image-curvature-fourform-grade20-q3-20100-cyclic-gpu.json"
ADAPTER_AUDIT = BASE / "actual-image-curvature-fourform-grade20-q3-20100-cyclic-independent-audit.json"
FIVE = BASE / "actual-image-curvature-fourform-grade20-q1-five-column-join.json"
OUT = BASE / "actual-image-curvature-fourform-grade20-q3-six-column-join.json"
KERNEL = ((-3, -10, 24, 154, 0, 0),
          (43, -62, 52, 0, 22, 0),
          (-351, -1368, 234, 0, 0, 440))


def linear(columns: list[list[dict[int, int]]], op: int, coeffs: tuple[int, ...]) -> dict[int, int]:
    keys = set().union(*(set(column[op]) for column in columns))
    return {cell: value for cell in keys
            if (value := sum(coeffs[i] * columns[i][op].get(cell, 0) for i in range(6)))}


def main() -> None:
    assert json.loads(FIVE.read_text())["passed"]
    source = json.loads(SOURCE.read_text())
    audit = json.loads(ADAPTER_AUDIT.read_text())
    assert source["passed"] and audit["passed"]
    assert source["payload_sha256"] == "ca874b35546d5eff1b9880c16340b693c739a2f96dd5223f6b461131d5810326"
    bindings = {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, ADAPTER_AUDIT, FIVE)}
    columns = []
    for index, (name, grade) in enumerate(zip(NAMES, GRADES)):
        run = OLD if index < 4 else NEW
        path = run / f"{name}.bin"
        columns.append(sparse(path, grade))
        bindings[str(path.relative_to(ROOT))] = sha(path)
    path = RUN / "q3-20100.bin"
    report = RUN / "q3-20100.json"
    data = json.loads(report.read_text())
    assert data["passed"] and data["source_grade"] == 6
    assert data["matrix_cells"] == data["matrix_checks"] == 1639960
    assert data["membership_nonzero"] == [0, 0, 60608]
    assert data["image_nonzero"] == 2272
    columns.append(sparse(path, 6))
    bindings[str(path.relative_to(ROOT))] = sha(path)
    bindings[str(report.relative_to(ROOT))] = sha(report)
    for mode in ("replay", "memcheck", "synccheck"):
        for ext in ("bin", "json"):
            p = RUN / f"q3-20100-{mode}.{ext}"
            assert sha(p) == sha(RUN / f"q3-20100.{ext}")
            bindings[str(p.relative_to(ROOT))] = sha(p)
    for mode in ("memcheck", "synccheck"):
        log = RUN / f"q3-20100-{mode}.log"
        assert "ERROR SUMMARY: 0 errors" in log.read_text()
        bindings[str(log.relative_to(ROOT))] = sha(log)
    branches = {}
    for branch, op in (("C_plus", 1), ("C_minus", 2)):
        rows = ((op, 740788), (3, 13884), (3, 16139))
        matrix = [[column[operator].get(cell, 0) for column in columns] for operator, cell in rows]
        determinant = det3([row[:3] for row in matrix])
        assert determinant == (-594381404897280000 if op == 1 else 594381404897280000)
        assert all(sum(row[i] * kernel[i] for i in range(6)) == 0
                   for row in matrix for kernel in KERNEL)
        supports = {}
        for operator in (op, 3):
            for kernel in KERNEL:
                assert not linear(columns, operator, kernel)
            supports["M_sigma" if operator == op else "N_old"] = len(set().union(*(set(c[operator]) for c in columns)))
        branches[branch] = {"rank": 3, "nullity": 3, "separating_rows": [[a, b] for a, b in rows],
                            "matrix": matrix, "minor": determinant,
                            "all_row_support_checked": supports,
                            "integer_kernel_basis": [list(k) for k in KERNEL]}
    images = [linear(columns, 0, kernel) for kernel in KERNEL]
    assert [len(x) for x in images] == [548, 548, 2276]
    outside = sorted(set(images[2]) - set(images[0]) - set(images[1]))
    assert len(outside) == 1728 and outside[0] == 84410
    rows = [[image.get(cell, 0) for image in images] for cell in (77186, 892950, 84410)]
    assert rows == [[1140480, 25470720, 60952320],
                    [-7983360, 172972800, -1314593280],
                    [0, 0, 30201600]]
    image_minor = det3(rows)
    assert image_minor == 12099182156442501120000
    receipt = {
        "schema": "p06-grade20-fourform-q3-six-column-join-v1",
        "passed": True,
        "ordered_columns": list(NAMES) + ["q3-theta26-20100"],
        "branches": branches,
        "Fhat_kernel_basis_support": [len(image) for image in images],
        "Fhat_third_image_outside_first_two_support": len(outside),
        "Fhat_three_by_three_rows": [[77186, *rows[0]], [892950, *rows[1]], [84410, *rows[2]]],
        "Fhat_three_by_three_minor": image_minor,
        "Fhat_map_rank": 3,
        "globality": "All six maps have grade20. Exact nonnull longitudinal highest C identities plus transverse210 relation descent, Spin10 equivariance, and polynomial density give global source constraints. The three Fhat image maps are independent by the displayed nonzero minor.",
        "scope": "Complete six-channel homogeneous grade20 regular-G4 source category only. No physical selector result for the new q3 line; no other grades or architectures.",
        "input_sha256": bindings,
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
