#!/usr/bin/env python3
"""Test whether guard-invisible old channels repair all six new invariant rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
SIX = BASE / "coupled_vector_320_t4_s3_sixrow_old_image_v1.json"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade5_frame_candidate_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_guardzero_sixrow_fit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(columns, rhs):
    n = len(columns)
    m = len(rhs)
    rows = [[Fraction(columns[j][i]) for j in range(n)] + [Fraction(rhs[i])]
            for i in range(m)]
    pivots = []
    rank = 0
    for j in range(n):
        pivot = next((i for i in range(rank, m) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        value = rows[rank][j]
        rows[rank] = [x / value for x in rows[rank]]
        for i in range(m):
            if i != rank and rows[i][j]:
                factor = rows[i][j]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[rank])]
        pivots.append(j)
        rank += 1
        if rank == m:
            break
    consistent = all(not rows[i][-1] for i in range(rank, m))
    if not consistent:
        return rank, False, []
    coefficients = [Fraction(0) for _ in range(n)]
    for i, j in enumerate(pivots):
        coefficients[j] = rows[i][-1]
    assert all(sum(x * col[i] for x, col in zip(coefficients, columns)) == rhs[i]
               for i in range(m))
    return rank, True, coefficients


def main():
    source, six, residual = [json.loads(p.read_text()) for p in (SOURCE, SIX, RESIDUAL)]
    assert all(x["passed"] for x in (source, six, residual))
    guard_columns, bindings = images.read_columns(source)
    labels = source["column_labels"]
    assert len(labels) == len(guard_columns) == 275
    guard_zero = [label for label, column in zip(labels, guard_columns)
                  if not column and label in six["columns"]]
    assert len(guard_zero) == 122
    columns = [[part for pair in six["columns"][label] for part in pair]
               for label in guard_zero]
    rhs = [-part for _, *pair in residual["first_nonzero_invariant_rows"]
           for part in pair]
    assert len(rhs) == 12
    rank, consistent, coefficients = solve(columns, rhs)
    terms = [{"label": label, "coefficient": [value.numerator, value.denominator]}
             for label, value in zip(guard_zero, coefficients) if value]
    result = {
        "schema": "coupled-vector-320-t4-s3-guardzero-sixrow-fit-v1",
        "passed": True,
        "guard_zero_old_channels": len(guard_zero),
        "sixrow_image_rank": rank,
        "sixrow_residual_in_image": consistent,
        "repair_terms": terms,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in bindings | {SOURCE, SIX, RESIDUAL, Path(__file__)}},
        "boundary": "Exact six-row screen using old channels individually zero on the 192 recorded guard keys. A positive fit is not a complete grade-five or grade-four repair; other invariant rows and source constraints remain open.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), consistent, rank, len(terms))


if __name__ == "__main__":
    main()
