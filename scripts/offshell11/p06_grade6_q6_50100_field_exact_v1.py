#!/usr/bin/env python3
"""Exact D5-highest field coefficients for the grade-six 50100 source."""

import hashlib
import json
import math
from pathlib import Path

from p06_grade18_q4_20010_longitudinal_export import (
    field_combine, field_pair, field_step, fifth)
from p06_grade20_q3_20100_pbw_paths import independent
from p06_grade20_q3_20100_longitudinal_export import rank_kernel

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PREFLIGHT = P06 / "actual-image-curvature-fourform-grade6-q6-50100-field-path-preflight-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-q6-50100-field-exact-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    pre = json.loads(PREFLIGHT.read_text())
    assert pre["passed"] and pre["final_path_count"] == 158
    seed = {((0, 0, 0, 0, 0), (0, 1, 2)): 1}
    paths = [tuple(path) for path in pre["final_paths"]]
    columns = []
    for path in paths:
        state = seed
        for root in path:
            state = field_step(state, root, False)
        assert state
        columns.append(state)
    images = [[field_step(state, root, True) for state in columns]
              for root in range(4)]
    images.append([fifth(state, field_step) for state in columns])
    pivots, rows = {}, []
    for block in images:
        for key in sorted(set().union(*(set(state) for state in block))):
            row = [state.get(key, 0) for state in block]
            if independent({i: value for i, value in enumerate(row) if value}, pivots):
                rows.append(row)
    assert len(rows) == 157
    rank, kernel = rank_kernel(rows, len(columns))
    assert rank == 157 and len(kernel) == 1
    denominator = math.lcm(*(value.denominator for value in kernel[0]))
    coefficients = [int(value * denominator) for value in kernel[0]]
    divisor = math.gcd(*coefficients)
    coefficients = [value // divisor for value in coefficients]
    assert any(coefficients)
    assert all(sum(coefficient * state.get(key, 0)
                   for coefficient, state in zip(coefficients, block)) == 0
               for block in images for key in set().union(*(set(state) for state in block)))
    field = field_combine(columns, coefficients)
    assert field and all(not field_step(field, root, True) for root in range(4))
    assert not fifth(field, field_step)
    physical = ((5, 5, 5, 5, 5), (0, 1, 2))
    coordinate = field.get(physical, 0)
    pairing, hits = field_pair(field, physical)
    assert coordinate and pairing
    report = {"schema": "p06-grade6-q6-50100-field-exact-v1", "passed": True,
              "final_path_count": len(paths), "raising_independent_rows": len(rows),
              "raising_exact_rank": rank, "integer_path_coefficients": coefficients,
              "coefficient_max_abs": max(map(abs, coefficients)),
              "field_support": len(field), "physical_z5_B_coordinate": coordinate,
              "physical_z5_B_opposite_invariant_pairing": str(pairing),
              "pairing_hits": hits,
              "input_sha256": {str(PREFLIGHT.relative_to(ROOT)): sha(PREFLIGHT)},
              "scope": "Exact unique field-side D5-highest 50100 path combination with all-row raising residual zero and nonzero physical invariant pairing. Theta18 source descendant, cyclic payload, i64 bound, GPU C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), rank, len(field), coordinate, pairing)


if __name__ == "__main__":
    main()
