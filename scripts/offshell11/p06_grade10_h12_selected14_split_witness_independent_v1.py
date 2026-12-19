#!/usr/bin/env python3
"""Independent selected-cell proof of actual h12 split-jet rank nine."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
SELECTED = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
UPPER = BASE / "actual-image-curvature-fourform-grade10-h12-active-coordinate-image-bound-v1.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-actual-jet-rank-selected14-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected14-split-witness-independent-v1.json"
PIVOTS = ((37, 2), (34, 4), (35, 4), (26, 6), (27, 6),
          (28, 6), (29, 6), (30, 6), (10, 8))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def permutation_sign(radical, active):
    return -1 if sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                     for i in range(16)) & 1 else 1


def rank(rows):
    matrix = [[Fraction(x) for x in row] for row in rows]
    if not matrix:
        return 0
    pivot = 0
    for col in range(len(matrix[0])):
        hit = next((r for r in range(pivot, len(matrix)) if matrix[r][col]), None)
        if hit is None:
            continue
        matrix[pivot], matrix[hit] = matrix[hit], matrix[pivot]
        divisor = matrix[pivot][col]
        matrix[pivot] = [x / divisor for x in matrix[pivot]]
        for row in range(pivot + 1, len(matrix)):
            scale = matrix[row][col]
            if scale:
                matrix[row] = [x - scale * y for x, y in zip(matrix[row], matrix[pivot])]
        pivot += 1
        if pivot == len(matrix):
            break
    return pivot


def cell(formal, output_mask, local):
    output_radical, output_active = output_mask & 65535, output_mask >> 16
    occupied = output_radical | output_active
    doubled = output_radical & output_active
    single = occupied ^ doubled
    total = 0
    contributor = None
    for input_mask, value in formal.items():
        input_radical, input_active = input_mask & 65535, input_mask >> 16
        if input_radical | input_active != occupied:
            continue
        if input_radical & input_active != doubled:
            continue
        coefficient = value * permutation_sign(input_radical, input_active)
        for i in range(16):
            if not (single >> i) & 1:
                continue
            a, b, c, d = local[i]
            input_bit = (input_active >> i) & 1
            output_bit = (output_active >> i) & 1
            coefficient *= ((a, b), (c, d))[output_bit][input_bit]
            if not coefficient:
                break
        if coefficient:
            total += coefficient
            contributor = (input_mask, coefficient)
    total *= (1 << doubled.bit_count()) * permutation_sign(output_radical, output_active)
    assert total % 2 == 0
    return total // 2, contributor


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    selected = json.loads(SELECTED.read_text())
    upper = json.loads(UPPER.read_text())
    producer = json.loads(PRODUCER.read_text())
    assert all(item["passed"] for item in (manifest, selected, upper, producer))
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    matrix = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(matrix[i, i]), int(matrix[i, i + 16]),
              int(matrix[i + 16, i]), int(matrix[i + 16, i + 16])) for i in range(16)]
    sources = {index: formal_source(manifest["ordered_columns"][index]) for index, _ in PIVOTS}
    masks = sorted({(item["radical_degree"], item["mask"])
                    for branch in producer["branches"].values() for item in branch["witness_rows"]})
    values = {}
    mutation = None
    for n, mask in masks:
        for index, degree in PIVOTS:
            if degree != n:
                continue
            value, contributor = cell(sources[index], mask, local)
            values[n, mask, index] = value
            if mutation is None and contributor is not None:
                input_mask, coefficient = contributor
                changed = dict(sources[index])
                changed[input_mask] += 2
                delta = cell(changed, mask, local)[0] - value
                assert delta != 0
                mutation = {"source_index": index, "radical_degree": n,
                            "output_mask": mask, "input_mask": input_mask,
                            "formal_coefficient_plus_two_delta": delta}
    assert mutation is not None
    branches = {}
    for branch in ("plus", "minus"):
        basis = [[Fraction(x) for x in row]
                 for row in selected["branches"][branch]["remaining_source_basis"]]
        assert len(basis) == 14 and rank(basis) == 14
        projected = []
        for item in producer["branches"][branch]["witness_rows"]:
            n, mask = item["radical_degree"], item["mask"]
            relevant = [index for index, degree in PIVOTS if degree == n]
            row = [sum(values[n, mask, index] * basis_vector[index]
                       for index in relevant) for basis_vector in basis]
            assert [str(x) for x in row] == item["row"]
            projected.append(row)
        assert rank(projected) == 9
        assert upper["branches"][branch]["active_h12_coordinate_rank"] == 9
        branches[branch] = {"selected_split_cell_rank": 9,
                            "formal_coordinate_upper_rank": 9,
                            "actual_h12_split_jet_kernel_dimension": 5,
                            "selected_cell_count": len(projected)}
    report = {
        "schema": "p06-grade10-h12-selected14-split-witness-independent-v1",
        "passed": True,
        "branches": branches,
        "source_supports": {str(index): len(formal) for index, formal in sources.items()},
        "one_record_mutation": mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, SELECTED, UPPER, PRODUCER, GAMMA)},
        "scope": "Independent per-cell local-pair coefficient extraction on nine actual h12 split-jet source channels, with exact selected14D witness rows and rational rank nine. Formal coordinate rank nine gives the matching upper bound. Source-only, no h12 target or ambient-correction claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
