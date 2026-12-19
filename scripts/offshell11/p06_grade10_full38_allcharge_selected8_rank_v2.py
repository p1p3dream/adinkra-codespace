#!/usr/bin/env python3
"""Exact all-charge Fhat rank on the certified grade-ten selected eight-plane."""

import hashlib
import json
import math
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade10-full38-allcharge-v2"
SOURCE = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_allcharge_v2.cu"
MANIFEST = P06 / "actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
FINAL = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
AUX = P06 / "actual-image-curvature-fourform-grade10-full-charge-fhat-scope-independent-v2.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-full38-allcharge-selected8-rank-v2.json"
CELLS = [0, 2, 3, 6, 7, 22, 38, 90, 866998, 866999]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def value_at(blob, cell):
    count = struct.unpack_from("<I", blob, 16)[0]
    lo, hi = 0, count
    while lo < hi:
        mid = (lo + hi) // 2
        key = struct.unpack_from("<I", blob, 20 + 12 * mid)[0]
        if key < cell:
            lo = mid + 1
        else:
            hi = mid
    if lo < count and struct.unpack_from("<I", blob, 20 + 12 * lo)[0] == cell:
        return struct.unpack_from("<q", blob, 24 + 12 * lo)[0]
    return 0


def bareiss(matrix):
    a = [row[:] for row in matrix]
    n = len(a)
    sign, previous = 1, 1
    for k in range(n - 1):
        if not a[k][k]:
            pivot = next((i for i in range(k + 1, n) if a[i][k]), None)
            if pivot is None:
                return 0
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        p = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * p - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = p
    return sign * a[-1][-1]


def main():
    assert not OUT.exists()
    code = SOURCE.read_text()
    assert "if(abs(charge(states[col]))==6)" not in code
    assert "source all-charge Fhat" in code
    assert "value+=H[offset[row]+k]*(A[ao[mid]+j]+(mid==col?660:0));" in code
    manifest = json.loads(MANIFEST.read_text())
    selected11 = json.loads(SELECTED11.read_text())
    final = json.loads(FINAL.read_text())
    aux = json.loads(AUX.read_text())
    assert manifest["passed"] and selected11["passed"] and final["passed"] and aux["passed"]
    assert manifest["columns"] == 38
    columns = []
    binary_sha = {}
    for entry in manifest["ordered_columns"]:
        i = entry["index"]
        path = RUN / f"column{i:02d}-normal.bin"
        report = json.loads((RUN / f"column{i:02d}-normal.json").read_text())
        blob = path.read_bytes()
        assert blob[:8] == b"P06GAV1\0"
        assert struct.unpack_from("<II", blob, 8) == (1639960, entry["formal_degree"])
        assert report["passed"] and report["source_grade"] == entry["formal_degree"]
        assert report["matrix_cells"] == report["matrix_checks"] == 1639960
        assert report["scope"].startswith("Exact raw typed A330 source all-charge Fhat")
        columns.append([value_at(blob, cell) for cell in CELLS])
        binary_sha[path.name] = sha(path)
    rows = [[columns[j][k] for j in range(38)] for k in range(len(CELLS))]
    assert rows[-1] == rows[-2]
    branches = {}
    for sign in ("plus", "minus"):
        eight = [[Fraction(x) for x in row] for row in final["branches"][sign]["source_kernel_basis"]]
        eleven = [[Fraction(x) for x in row] for row in selected11["branches"][sign]["remaining_full38_source_basis"]]
        assert len(eight) == 8 and all(len(row) == 11 for row in eight)
        assert len(eleven) == 11 and all(len(row) == 38 for row in eleven)
        full = [[sum(eight[r][k] * eleven[k][j] for k in range(11)) for j in range(38)]
                for r in range(8)]
        integer = []
        for row in full:
            den = math.lcm(*(x.denominator for x in row))
            scaled = [int(x * den) for x in row]
            divisor = math.gcd(*scaled)
            integer.append([x // divisor for x in scaled])
        witness = [[sum(rows[k][j] * integer[r][j] for j in range(38)) for r in range(8)]
                   for k in range(8)]
        determinant = bareiss(witness)
        assert determinant != 0
        off_charge = [sum(rows[k][j] * full[0][j] for j in range(38)) for k in (8, 9)]
        assert [str(x) for x in off_charge] == aux["branches"][sign]["off_charge_unfiltered_image"]
        branches[sign] = {
            "selected_source_dimension": 8,
            "all_charge_fhat_rank_on_selected8": 8,
            "exact_witness_cell_indices": CELLS[:8],
            "exact_witness_matrix_integer_scaled": witness,
            "bareiss_determinant": str(determinant),
            "vacuum_charge_two_cell_indices": CELLS[8:],
            "vacuum_charge_two_values_on_selected8_basis0": [str(x) for x in off_charge],
        }
    report = {
        "schema": "p06-grade10-full38-allcharge-selected8-rank-v2",
        "passed": True,
        "branches": branches,
        "all38_normal_binary_sha256": binary_sha,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, MANIFEST, SELECTED11, FINAL, AUX)},
        "scope": "Exact full-all-charge normalized-nonnull Fhat is injective on the certified eight-dimensional selected source kernel in both sign branches. This does not establish selector compatibility, physical-null retention, image-only descent, mixed-grade behavior, or off-shell existence.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))
    for sign in ("plus", "minus"):
        print(sign, "rank", branches[sign]["all_charge_fhat_rank_on_selected8"],
              "determinant digits", len(branches[sign]["bareiss_determinant"]))


if __name__ == "__main__":
    main()
