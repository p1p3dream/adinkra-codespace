#!/usr/bin/env python3
"""Complete grade20 source-level G4 relation and C_sigma rank closure."""

from __future__ import annotations

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade24-longitudinal-stream-v1"
OUT = BASE / "actual-image-curvature-fourform-grade20-complete-source-closure.json"
NAMES = ("q0-theta24", "q1-theta26", "q2-theta28-00010", "q3-theta30")
RELATIONS = (
    ("actual-image-curvature-fourform-grade20-parameter-inventory.json",
     "419319e540e9481d01eefe882a3099ad67f866d0228d1d016eb790aa46595e17"),
    ("actual-image-curvature-fourform-grade20-q2-relation-rank.json",
     "398fc0591e4e14d7244f673d078de4f0aa81dec1a9d8ecc7038a110589c9edbc"),
    ("actual-image-curvature-fourform-grade20-q3-relation-rank.json",
     "3808698ae67dcd26723061579e7603d8ee15766e451c908ac6167b1caca96a44"),
    ("actual-image-curvature-fourform-grade20-q4-q5-relation-rank.json",
     "d7201b3235967fae917483d072ec3d23fdc453b0296dde2479c3644a4d5715ae"),
)
GRADE24_SEAL = BASE / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
GRADE24_SHA = "14e09030d0fc2867e1ce2139033cbe3c6ca6b4ecfcdad86cb7e7b72f69c2ca40"
COEFFICIENTS = (-3, -10, 24, 154)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", blob, 8)
    assert cells == 1639960
    assert grade in (2, 4, 6, 8)
    cursor = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, cursor)[0]
        cursor += 4
        values = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", blob, cursor)
            cursor += 12
            assert value and cell not in values
            values[cell] = value
        channels.append(values)
    assert cursor == len(blob)
    return grade, channels


def determinant3(matrix):
    a = [[Fraction(value) for value in row] for row in matrix]
    return int(
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    )


def main():
    bindings = {}
    for name, digest in RELATIONS:
        path = BASE / name
        assert sha(path) == digest
        assert json.loads(path.read_text())["passed"]
        bindings[str(path.relative_to(ROOT))] = digest
    assert sha(GRADE24_SEAL) == GRADE24_SHA
    seal = json.loads(GRADE24_SEAL.read_text())
    assert seal["passed"] and seal["four_mode_byte_identical_json_and_sparse"]
    assert seal["sanitizer_errors"] == 0
    assert seal["unique_primitive_constrained_coefficients"] == [-3, -10, -2, 26, 0, 154]
    bindings[str(GRADE24_SEAL.relative_to(ROOT))] = GRADE24_SHA
    columns = []
    for name, grade in zip(NAMES, (8, 6, 4, 2)):
        path = RUN / f"{name}.bin"
        got_grade, channels = sparse(path)
        assert got_grade == grade
        columns.append(channels)
        bindings[str(path.relative_to(ROOT))] = sha(path)
        report = RUN / f"{name}.json"
        data = json.loads(report.read_text())
        assert data["passed"] and data["matrix_cells"] == data["matrix_checks"] == 1639960
        bindings[str(report.relative_to(ROOT))] = sha(report)
    results = {}
    for branch, op in (("C_plus", 1), ("C_minus", 2)):
        chosen_rows = ((op, 740788), (3, 13884), (3, 16139))
        matrix = [[column[operator].get(cell, 0) for column in columns]
                  for operator, cell in chosen_rows]
        assert all(sum(row[i] * COEFFICIENTS[i] for i in range(4)) == 0
                   for row in matrix)
        det = determinant3([row[:3] for row in matrix])
        assert det == (-594381404897280000 if op == 1 else 594381404897280000)
        support = {}
        for operator in (op, 3):
            keys = set().union(*(set(column[operator]) for column in columns))
            residual = {key: sum(COEFFICIENTS[i] * columns[i][operator].get(key, 0)
                                 for i in range(4)) for key in keys}
            assert not any(residual.values())
            support["M_sigma" if operator == op else "N_old"] = len(keys)
        results[branch] = {
            "separating_rows": [[operator, cell] for operator, cell in chosen_rows],
            "four_column_matrix": matrix,
            "first_three_column_minor": det,
            "all_row_support_checked": support,
            "exact_kernel": COEFFICIENTS,
            "rank": 3,
        }
    keys = set().union(*(set(column[0]) for column in columns))
    image = {key: value for key in keys
             if (value := sum(COEFFICIENTS[i] * columns[i][0].get(key, 0)
                              for i in range(4)))}
    assert len(image) == 548 and image[77186] == 1140480
    receipt = {
        "schema": "p06-grade20-four-line-partial-rank-v2",
        "passed": True,
        "complete_classification_valid": False,
        "supersession": "The former 13-to-4 completeness claim is rejected. It tested the full pointwise null ker P_G, including a nonliftable 36-dimensional component, instead of the regular polynomial/DVR ker P_G=ker i_p. q1 theta22 i_p A and q3 theta26 20100 are additional regular G4 candidates.",
        "tested_subfamily": "Four explicit polynomial P_G-composition maps only: P_G, i_p P_G, p² P_G, p² i_p P_G.",
        "ordered_relation_descending_basis": [
            "q2 theta24 P_G A",
            "q3 theta26 i_p P_G A",
            "q4 theta28 p² P_G A",
            "q5 theta30 p² i_p P_G A",
        ],
        "unit_nonnull_normalization": "At p=z with p²=1, longitudinal A=z wedge B has P_G A=A, so the four basis columns are exactly the archived grade24 longitudinal q0,q1,q2-00010,q3 streams in this order. No hidden q2 factor is inserted.",
        "branches": results,
        "Fhat_on_unique_line": {
            "support": len(image),
            "first_canary": [77186, image[77186]],
        },
        "globality": "Within this four-column subfamily, all source maps have common homogeneous scale q+(32-theta)/2=6. Spin10 covariance and polynomial density globalize the exact one-line constrained kernel.",
        "inference": "Only the four explicit P_G-composition maps have C_sigma rank3 and unique survivor T composed with P_G. No complete grade20 G4 classification follows.",
        "boundary": "q1 theta22 i_p A and q3 theta26 20100 remain untested in C_sigma. The earlier complete-class theorem is withdrawn. Image-only relation descent and other grades also remain open.",
        "input_sha256": bindings,
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
