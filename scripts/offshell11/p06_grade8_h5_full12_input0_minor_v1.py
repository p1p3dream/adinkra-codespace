#!/usr/bin/env python3
"""Exact raw input-zero source-target minor for twelve first-height-five channels."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade8-h5-full12-input0-outputs-v1.json"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade8-h5-full12-input0-minor-v1.json"
INDICES = [8, 9, 10, 11, 12, 13, 29, 30, 31, 32, 40, 41]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(matrix):
    rows = [row[:] for row in matrix]
    answer = Fraction(1)
    for col in range(len(rows)):
        pivot_row = next((i for i in range(col, len(rows)) if rows[i][col]), None)
        assert pivot_row is not None
        if pivot_row != col:
            rows[col], rows[pivot_row] = rows[pivot_row], rows[col]
            answer = -answer
        pivot = rows[col][col]
        answer *= pivot
        for i in range(col + 1, len(rows)):
            factor = rows[i][col] / pivot
            for j in range(col + 1, len(rows)):
                rows[i][j] -= factor * rows[col][j]
            rows[i][col] = Fraction(0)
    return answer


def main():
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    assert source["passed"] and source["source_indices"] == INDICES
    states = sorted({state for row in source["rows"]
                     for state, value in row["full_output_numerator"] if value})
    assert len(states) == 160
    response = [dict(row["full_output_numerator"]) for row in source["rows"]]
    basis = {}
    selected = []
    for state in states:
        row = [Fraction(values.get(state, 0), source["rows"][i]["denominator"])
               for i, values in enumerate(response)]
        reduced = list(row)
        for pivot_index, pivot in basis.items():
            coefficient = reduced[pivot_index]
            if coefficient:
                reduced = [x - coefficient * y for x, y in zip(reduced, pivot)]
        pivot_index = next((i for i, value in enumerate(reduced) if value), None)
        if pivot_index is None:
            continue
        pivot = reduced[pivot_index]
        basis[pivot_index] = [x / pivot for x in reduced]
        selected.append((state, row))
        if len(selected) == 12:
            break
    assert len(selected) == 12
    minor = determinant([row for _, row in selected])
    assert minor != 0
    result = {
        "schema": "p06-grade8-h5-full12-input0-minor-v1",
        "passed": True,
        "literal_input": 0,
        "output_union_count": len(states),
        "minor_output_states": [state for state, _ in selected],
        "source_indices": INDICES,
        "exact_minor_determinant": str(minor),
        "raw_source_rank": 12,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, Path(__file__))},
        "scope": "Exact raw input-zero full-target source rank for twelve first-h5 channels. N4+sN2+s^2N0 correction and selector are not included.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result["minor_output_states"], result["raw_source_rank"])


if __name__ == "__main__":
    main()
