#!/usr/bin/env python3
"""Exact all-row five-column grade20 longitudinal C and image join."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OLD = BASE / "curvature-fourform-grade24-longitudinal-stream-v1"
NEW = BASE / "curvature-fourform-grade20-q1-longitudinal-stream-v1"
NAMES = ("q0-theta24", "q1-theta26", "q2-theta28-00010", "q3-theta30", "q1-theta22")
GRADES = (8, 6, 4, 2, 10)
K0 = (-3, -10, 24, 154, 0)
K1 = (43, -62, 52, 0, 22)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path: Path, grade: int) -> list[dict[int, int]]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, found_grade = struct.unpack_from("<II", blob, 8)
    assert cells == 1639960 and found_grade == grade
    cursor = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, cursor)[0]
        cursor += 4
        values: dict[int, int] = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", blob, cursor)
            cursor += 12
            assert value and cell < cells and cell not in values
            values[cell] = value
        channels.append(values)
    assert cursor == len(blob)
    return channels


def linear(columns: list[list[dict[int, int]]], op: int, coeffs: tuple[int, ...]) -> dict[int, int]:
    keys = set().union(*(set(column[op]) for column in columns))
    return {cell: value for cell in keys
            if (value := sum(coeffs[i] * columns[i][op].get(cell, 0) for i in range(5)))}


def det3(a: list[list[int]]) -> int:
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def main() -> None:
    source_receipt = BASE / "actual-image-curvature-fourform-grade20-q1-longitudinal-source.json"
    source = json.loads(source_receipt.read_text())
    assert source["passed"] and source["payload_sha256"] == "96e90189a0ba02414ec9193cb1a928dcadfe89ff50c9bf26232df00f98c74d98"
    bindings = {str(source_receipt.relative_to(ROOT)): sha(source_receipt)}
    columns = []
    for index, (name, grade) in enumerate(zip(NAMES, GRADES)):
        run = OLD if index < 4 else NEW
        path = run / f"{name}.bin"
        report = run / f"{name}.json"
        data = json.loads(report.read_text())
        assert data["passed"] and data["source_grade"] == grade
        assert data["matrix_cells"] == data["matrix_checks"] == 1639960
        columns.append(sparse(path, grade))
        bindings[str(path.relative_to(ROOT))] = sha(path)
        bindings[str(report.relative_to(ROOT))] = sha(report)
    new_report = json.loads((NEW / "q1-theta22.json").read_text())
    assert new_report["image_nonzero"] == 548 and new_report["membership_nonzero"] == [4, 4, 60608]
    assert (NEW / "q1-theta22-memcheck.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
    assert (NEW / "q1-theta22-synccheck.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
    for mode in ("replay", "memcheck", "synccheck"):
        assert sha(NEW / f"q1-theta22-{mode}.bin") == sha(NEW / "q1-theta22.bin")
        assert sha(NEW / f"q1-theta22-{mode}.json") == sha(NEW / "q1-theta22.json")
        bindings[str((NEW / f"q1-theta22-{mode}.bin").relative_to(ROOT))] = sha(NEW / f"q1-theta22-{mode}.bin")
        bindings[str((NEW / f"q1-theta22-{mode}.json").relative_to(ROOT))] = sha(NEW / f"q1-theta22-{mode}.json")
    results = {}
    for branch, op in (("C_plus", 1), ("C_minus", 2)):
        rows = ((op, 740788), (3, 13884), (3, 16139))
        matrix = [[column[operator].get(cell, 0) for column in columns] for operator, cell in rows]
        determinant = det3([row[:3] for row in matrix])
        assert determinant == (-594381404897280000 if op == 1 else 594381404897280000)
        assert all(sum(row[i] * K0[i] for i in range(5)) == 0 for row in matrix)
        assert all(sum(row[i] * K1[i] for i in range(5)) == 0 for row in matrix)
        checked = {}
        for operator in (op, 3):
            assert not linear(columns, operator, K0)
            assert not linear(columns, operator, K1)
            checked["M_sigma" if operator == op else "N_old"] = len(set().union(*(set(c[operator]) for c in columns)))
        results[branch] = {"rank": 3, "nullity": 2, "minor": determinant,
                           "separating_rows": [[a, b] for a, b in rows],
                           "matrix": matrix, "all_row_support_checked": checked,
                           "integer_kernel_basis": [list(K0), list(K1)]}
    old_image = linear(columns, 0, K0)
    new_image = linear(columns, 0, K1)
    assert len(old_image) == len(new_image) == 548
    assert set(old_image) == set(new_image)
    common = {cell for cell in old_image if 3 * new_image[cell] == 67 * old_image[cell]}
    exceptional = {cell for cell in old_image if 3 * new_image[cell] == -65 * old_image[cell]}
    assert len(common) == 544 and exceptional == {892950, 892964, 895820, 895834}
    assert common | exceptional == set(old_image)
    assert old_image[892950] == -7983360 and new_image[892950] == 172972800
    assert old_image[77186] == 1140480 and new_image[77186] == 25470720
    receipt = {
        "schema": "p06-grade20-fourform-q1-five-column-join-v1",
        "passed": True,
        "ordered_columns": list(NAMES),
        "branches": results,
        "image_relation": "On the 548 nonzero longitudinal cells the two image maps have ratios 67/3 on 544 cells and -65/3 on four cells. They are linearly independent. Both source maps vanish on transverse210.",
        "image_common_cells": len(common),
        "image_exceptional_cells": sorted(exceptional),
        "image_canaries": [[77186, old_image[77186], new_image[77186]], [892950, old_image[892950], new_image[892950]]],
        "globality": "All five maps have grade20. Spin10 covariance and polynomial density extend both nonnull longitudinal maps, including their independence, to global polynomial maps. No proportionality claim is made.",
        "selector_inference": "The q1 channel supplies a genuinely second constrained image map and may repair the h3 type768 selector failure. Its right-Q action is untested. The q3 theta26 20100 channel also remains untested.",
        "scope": "Exact five-column longitudinal C_plus/C_minus rank and two-ratio Fhat image separation only; no selector or complete grade20 result.",
        "input_sha256": bindings,
    }
    path = BASE / "actual-image-curvature-fourform-grade20-q1-five-column-join.json"
    path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(path))


if __name__ == "__main__":
    main()
