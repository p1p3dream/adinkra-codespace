#!/usr/bin/env python3
"""Independent full-charge sparse-stream rank replay on selected grade-ten sources."""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import math
import mmap
from pathlib import Path
import struct


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade10-full38-allcharge-v2"
RANK = P06 / "actual-image-curvature-fourform-grade10-full38-allcharge-selected8-rank-v2.json"
GPU = P06 / "actual-image-curvature-fourform-grade10-full38-allcharge-gpu-run-v2.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
FINAL = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
SOURCE = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_allcharge_v2.cu"
OUT = P06 / "actual-image-curvature-fourform-grade10-full38-allcharge-selected8-rank-independent-v1.json"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def det_gauss(matrix: list[list[int]]) -> int:
    a = [[Fraction(x) for x in row] for row in matrix]
    n = len(a)
    determinant = Fraction(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if a[r][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            determinant *= -1
        value = a[col][col]
        determinant *= value
        for row in range(col + 1, n):
            ratio = a[row][col] / value
            if ratio:
                for j in range(col + 1, n):
                    a[row][j] -= ratio * a[col][j]
                a[row][col] = 0
    assert determinant.denominator == 1
    return determinant.numerator


def sparse_cells(path: Path, wanted: list[int], expected_degree: int,
                 expected_digest: str, expected_count: int) -> list[int]:
    assert sha(path) == expected_digest
    with path.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as blob:
        assert blob[:8] == b"P06GAV1\0"
        assert struct.unpack_from("<II", blob, 8) == (1639960, expected_degree)
        offset = 16
        values = []
        for channel in range(4):
            count, = struct.unpack_from("<I", blob, offset)
            offset += 4
            if channel == 0:
                assert count == expected_count
                for cell in wanted:
                    low, high = 0, count
                    while low < high:
                        mid = (low + high) // 2
                        record_cell, = struct.unpack_from("<I", blob, offset + 12 * mid)
                        if record_cell < cell:
                            low = mid + 1
                        else:
                            high = mid
                    value = 0
                    if low < count:
                        record_cell, value_candidate = struct.unpack_from(
                            "<Iq", blob, offset + 12 * low)
                        if record_cell == cell:
                            value = value_candidate
                    values.append(value)
            if count:
                first, = struct.unpack_from("<I", blob, offset)
                last, = struct.unpack_from("<I", blob, offset + 12 * (count - 1))
                assert 0 <= first <= last < 1639960
            offset += 12 * count
        assert offset == len(blob)
        return values


def main() -> None:
    assert not OUT.exists()
    rank, gpu, selected, final = (json.loads(p.read_text()) for p in
                                  (RANK, GPU, SELECTED11, FINAL))
    assert all(x["passed"] for x in (rank, gpu, selected, final))
    code = SOURCE.read_text()
    assert "if(abs(charge(states[col]))==6)" not in code
    assert "value+=H[offset[row]+k]*(A[ao[mid]+j]+(mid==col?660:0));" in code
    cells = [0, 2, 3, 6, 7, 22, 38, 90, 866998, 866999]
    columns = []
    binary_hashes = {}
    assert len(gpu["columns"]) == 38
    for index, metadata in enumerate(gpu["columns"]):
        assert metadata["index"] == index
        path = RUN / f"column{index:02d}-normal.bin"
        digest = metadata["normal_bin_sha256"]
        assert digest == rank["all38_normal_binary_sha256"][path.name]
        assert digest == metadata["replay_bin_sha256"]
        report_path = RUN / f"column{index:02d}-normal.json"
        report = json.loads(report_path.read_text())
        assert sha(report_path) == metadata["normal_json_sha256"]
        assert report["image_nonzero"] == metadata["image_nonzero"]
        assert report["matrix_cells"] == 1639960
        columns.append(sparse_cells(path, cells, metadata["formal_degree"],
                                    digest, report["image_nonzero"]))
        binary_hashes[path.name] = digest
    rows = [[columns[c][r] for c in range(38)] for r in range(10)]
    assert rows[8] == rows[9]

    branches = {}
    for sign in ("plus", "minus"):
        eight = [[Fraction(x) for x in v] for v in
                 final["branches"][sign]["source_kernel_basis"]]
        eleven = [[Fraction(x) for x in v] for v in
                  selected["branches"][sign]["remaining_full38_source_basis"]]
        assert len(eight) == 8 and all(len(v) == 11 for v in eight)
        assert len(eleven) == 11 and all(len(v) == 38 for v in eleven)
        full = [[sum(eight[i][k] * eleven[k][j] for k in range(11))
                 for j in range(38)] for i in range(8)]
        primitive = []
        for v in full:
            denominator = math.lcm(*(x.denominator for x in v))
            integers = [int(x * denominator) for x in v]
            divisor = math.gcd(*integers)
            assert divisor > 0
            primitive.append([x // divisor for x in integers])
        witness = [[sum(rows[r][j] * primitive[c][j] for j in range(38))
                    for c in range(8)] for r in range(8)]
        assert witness == rank["branches"][sign]["exact_witness_matrix_integer_scaled"]
        determinant = det_gauss(witness)
        assert determinant != 0
        assert str(determinant) == rank["branches"][sign]["bareiss_determinant"]
        off_charge = [sum(rows[r][j] * full[0][j] for j in range(38))
                      for r in (8, 9)]
        assert off_charge[0] == off_charge[1] != 0
        assert [str(x) for x in off_charge] == rank["branches"][sign]["vacuum_charge_two_values_on_selected8_basis0"]
        branches[sign] = {
            "selected8_dimension": 8,
            "unfiltered_image_rank": 8,
            "witness_cells": cells[:8],
            "independent_fraction_gauss_determinant": str(determinant),
            "off_charge_cells": cells[8:],
            "off_charge_values_basis0": [str(x) for x in off_charge],
        }

    result = {
        "schema": "p06-grade10-full38-allcharge-selected8-rank-independent-v1",
        "passed": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (RANK, GPU, SELECTED11, FINAL, SOURCE)},
        "normal_binary_sha256": binary_hashes,
        "branches": branches,
        "scope": "Independent 38-column sparse-stream ABI and exact eight-cell minor replay "
                 "for the unfiltered full-charge Fhat map on the certified selected8 source "
                 "subspace. Its rank is eight in both sign branches. This is a necessary-gate "
                 "source subspace, not a full physical-null selector solution or lift.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
