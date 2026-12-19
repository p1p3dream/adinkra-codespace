#!/usr/bin/env python3
"""Exact eight-by-eight source-target minor for the grade-eight h3 preflight."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade8-h3-full8-input0-outputs-v1.json"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade8-h3-full8-input0-minor-v1.json"
STATES = (296, 872, 920, 1976, 2018, 4082, 5738, 6122)


def determinant(matrix):
    rows = [row[:] for row in matrix]
    answer = Fraction(1)
    for col in range(len(rows)):
        pivot_row = next((i for i in range(col, len(rows)) if rows[i][col]), None)
        if pivot_row is None:
            return Fraction(0)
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
    assert source["passed"] and source["source_indices"] == [17, 18, 19, 20, 21, 34, 35, 36]
    matrix = []
    for state in STATES:
        matrix.append([Fraction(dict(row["full_output_numerator"]).get(state, 0),
                                row["denominator"]) for row in source["rows"]])
    det = determinant(matrix)
    assert det == -3298059720582916866323457877852815360000000000000000000
    result = {
        "schema": "p06-grade8-h3-full8-input0-minor-v1",
        "passed": True,
        "literal_input": 0,
        "output_states": list(STATES),
        "source_indices": source["source_indices"],
        "determinant": str(det),
        "rank": 8,
        "input_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in (SOURCE, Path(__file__))},
        "scope": "Exact raw input-zero full-target source rank on eight first-h3 channels. Correction quotient and selector remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
