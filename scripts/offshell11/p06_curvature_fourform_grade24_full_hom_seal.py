#!/usr/bin/env python3
"""Exact full six-channel grade24 A330 constrained-source join."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
TRUN = BASE / "curvature-fourform-grade24-transverse-stream-v1"
LRUN = BASE / "curvature-fourform-grade24-longitudinal-stream-v1"
TNAMES = ("q0-theta24", "q2-theta28-00010", "q2-theta28-10002")
LNAMES = ("q0-theta24", "q1-theta26", "q2-theta28-00010", "q3-theta30")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(run: Path, name: str):
    data = (run / f"{name}.bin").read_bytes()
    assert data[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", data, 8)
    offset, channels = 16, []
    for _ in range(4):
        count = struct.unpack_from("<I", data, offset)[0]
        offset += 4
        values = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", data, offset)
            offset += 12
            assert value and cell not in values
            values[cell] = value
        channels.append(values)
    assert offset == len(data)
    return cells, grade, channels


def combination(columns, factors, operator):
    keys = sorted(set().union(*(column[2][operator] for column in columns)))
    return {cell: value for cell in keys
            if (value := sum(factor * column[2][operator].get(cell, 0)
                             for factor, column in zip(factors, columns)))}


def determinant(matrix):
    from fractions import Fraction
    work = [[Fraction(value) for value in row] for row in matrix]
    n = len(work)
    assert all(len(row) == n for row in work)
    result = Fraction(1)
    for column in range(n):
        pivot = next((row for row in range(column, n) if work[row][column]), None)
        assert pivot is not None
        if pivot != column:
            work[pivot], work[column] = work[column], work[pivot]
            result = -result
        value = work[column][column]
        result *= value
        for row in range(column + 1, n):
            factor = work[row][column] / value
            for col in range(column, n):
                work[row][col] -= factor * work[column][col]
    assert result.denominator == 1
    return int(result)


T = [sparse(TRUN, name) for name in TNAMES]
L = [sparse(LRUN, name) for name in LNAMES]
assert [column[1] for column in T] == [8, 4, 4]
assert [column[1] for column in L] == [8, 6, 4, 2]
assert all(column[0] == 1312584 for column in T)
assert all(column[0] == 1639960 for column in L)
assert all(not combination(T, (-3, -2, 0), operator) for operator in (1, 2, 3))
assert all(not combination(L, (-3, -10, 24, 154), operator) for operator in (1, 2, 3))
tf = combination(T, (-3, -2, 0), 0)
lf = combination(L, (-3, -10, 24, 154), 0)
assert len(tf) == 80 and tf[90876] == 6842880
assert len(lf) == 548 and lf[77186] == 1140480

# Column order: q0, q1, q2 p²A, q2 p wedge i_p A, q2 10002, q3.
# The transverse hook-only row makes longitudinal 10002 entries irrelevant
# to the displayed determinant. They need not be assembled.
transverse_a = [T[0][2][3].get(10607, 0), 0, T[1][2][3].get(10607, 0), 0,
                T[2][2][3].get(10607, 0)]
transverse_h = [0, 0, 0, 0, T[2][2][3].get(11969, 0)]


def longitudinal_row(operator, cell, branch):
    values = [column[2][operator].get(cell, 0) for column in L]
    return [values[0], values[1], values[2], values[2], 0]


def matrix(branch):
    return [transverse_a, transverse_h,
            longitudinal_row(branch, 740788, branch),
            longitudinal_row(3, 13884, branch),
            longitudinal_row(3, 16139, branch)]


plus_rows, minus_rows = matrix(1), matrix(2)
assert transverse_a == [133120, 0, -199680, 0, -37440]
assert transverse_h == [0, 0, 0, 0, 58240]
assert plus_rows[2] == [11531520, -2882880, 443520, 443520, 0]
assert plus_rows[3] == [-266240, -16640, 66560, 66560, 0]
assert plus_rows[4] == [532480, 416000, 133120, 133120, 0]
assert minus_rows[2] == [-x for x in plus_rows[2]]
assert minus_rows[3:] == plus_rows[3:]
plus_det, minus_det = determinant(plus_rows), determinant(minus_rows)
assert plus_det == -6912277236876727812096000000
assert minus_det == 6912277236876727812096000000

transverse_receipt = json.loads((BASE / "actual-image-curvature-fourform-grade24-transverse-join.json").read_text())
longitudinal_receipt = json.loads((BASE / "actual-image-curvature-fourform-grade24-longitudinal-sources.json").read_text())
assert transverse_receipt["passed"] and longitudinal_receipt["passed"]
assert transverse_receipt["constrained_transverse_kernel"] == [3, 2, 0]
inputs = [BASE / "actual-image-curvature-fourform-grade24-transverse-join.json",
          BASE / "actual-image-curvature-fourform-grade24-longitudinal-sources.json",
          ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_v1.cu",
          BASE / "actual-image-curvature-fourform-grade24-longitudinal-q0-mutant.bin"]
for name in LNAMES:
    normal_path = LRUN / f"{name}.json"
    normal = normal_path.read_bytes()
    report = json.loads(normal)
    assert report["passed"] and report["matrix_cells"] == report["matrix_checks"] == 1639960
    assert report["target_weight"] == [2, 2, 2, 0, 0]
    inputs += [normal_path, LRUN / f"{name}.bin",
               BASE / f"actual-image-curvature-fourform-grade24-longitudinal-{name}.bin"]
    for mode in ("replay", "memcheck", "synccheck"):
        report_path = LRUN / f"{name}-{mode}.json"
        sparse_path = LRUN / f"{name}-{mode}.bin"
        assert report_path.read_bytes() == normal
        assert sparse_path.read_bytes() == (LRUN / f"{name}.bin").read_bytes()
        inputs += [report_path, sparse_path]
        if mode in ("memcheck", "synccheck"):
            log = LRUN / f"{name}-{mode}.log"
            assert "ERROR SUMMARY: 0 errors" in log.read_text()
            inputs.append(log)
mutation = json.loads((LRUN / "q0-mutation.json").read_text())
assert mutation["membership_first_value"] == [11535480, -11535480, -268320]
inputs += [LRUN / "q0-mutation.json", LRUN / "q0-mutation.bin"]

seal = {
    "schema": "p06-curvature-fourform-grade24-full-hom-seal-v1",
    "passed": True,
    "complete_hom_dimensions_by_q": [1, 1, 3, 1, 0],
    "column_order": ["q0 theta24 00010", "q1 theta26 00100",
                     "q2 theta28 00010 p²A", "q2 theta28 00010 p wedge i_p A",
                     "q2 theta28 10002", "q3 theta30 00100"],
    "unique_primitive_constrained_coefficients": [-3, -10, -2, 26, 0, 154],
    "C_plus_rank5_rows_excluding_q3": plus_rows,
    "C_plus_rank5_minor": plus_det,
    "C_minus_rank5_rows_excluding_q3": minus_rows,
    "C_minus_rank5_minor": minus_det,
    "all_cell_transverse_residual_zero": True,
    "all_cell_longitudinal_residual_zero": True,
    "transverse_Fhat": {"nonzero_cells": len(tf), "first_canary": [90876, tf[90876]]},
    "longitudinal_Fhat": {"nonzero_cells": len(lf), "first_canary": [77186, lf[77186]]},
    "generic_nonnull_rank": 330,
    "generic_nonnull_rank_argument": "At p=z, Spin10 Lambda4(V11)=210 plus 120. The polynomial source maps and M_sigma/N_old/Fhat operators are equivariant. Exact highest-vector residual vanishing extends to each irreducible; each Fhat highest image is nonzero, so the map is injective on both and hence on their direct sum. Formal degrees k=(8,6,4,2) and momentum degrees q=(0,1,2,3) all scale as t^(q+k/2)=t^4 under p->tp,D->sqrt(t)D. The unit nonnull Lorentz orbit plus common dilation covers the nonnull locus; polynomial density extends the source identity to null momenta and the origin.",
    "complete_weight_cells": {"transverse210": 1312584, "longitudinal120": 1639960},
    "four_mode_byte_identical_json_and_sparse": True,
    "sanitizer_errors": 0,
    "mutation": {"source_input_mask": 516102, "coefficient_before_after": [8, 9],
                 "M_plus_first_before_after": [11531520, 11535480],
                 "N_old_first_before_after": [-266240, -268320]},
    "scope": "A unique homogeneous grade24 unrestricted A330 polynomial source map enters C_plus intersect C_minus and has generic-nonnull Fhat rank330. No null physical84 retention, curvature-generator relation/gauge descent, supersymmetry chain map, or off-shell action is claimed.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
}
path = BASE / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
path.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(sha(path))
