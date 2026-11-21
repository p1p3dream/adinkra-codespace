#!/usr/bin/env python3
"""Independent exact 8-to-2 selected h4 gate binding."""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-necessary-binder-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-binder-independent-v1.json"
OUTPUTS = [872, 920, 962, 1976, 2018, 2996]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref_nullspace(rows, width):
    matrix = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    active = 0
    for col in range(width):
        pivot = next((r for r in range(active, len(matrix)) if matrix[r][col]), None)
        if pivot is None:
            continue
        matrix[active], matrix[pivot] = matrix[pivot], matrix[active]
        divisor = matrix[active][col]
        matrix[active] = [x / divisor for x in matrix[active]]
        for r in range(len(matrix)):
            if r != active and matrix[r][col]:
                factor = matrix[r][col]
                matrix[r] = [matrix[r][j] - factor * matrix[active][j]
                             for j in range(width)]
        pivots.append(col)
        active += 1
        if active == len(matrix):
            break
    free = [j for j in range(width) if j not in pivots]
    null = []
    for col in free:
        vector = [Fraction(0) for _ in range(width)]
        vector[col] = 1
        for row, pivot in enumerate(pivots):
            vector[pivot] = -matrix[row][col]
        null.append(vector)
    return pivots, null


def main() -> None:
    assert not OUT.exists()
    binder = json.loads(PRODUCER.read_text())
    assert binder["passed"]
    bound = {}
    for name, digest in binder["input_sha256"].items():
        path = ROOT / name
        assert sha(path) == digest
        bound[name] = json.loads(path.read_text())
        assert bound[name]["passed"]
    target = bound[str((P06 / "actual-image-curvature-fourform-grade10-selected8-h4-fulloutput-independent-v1.json").relative_to(ROOT))]
    allcharge = bound[str((P06 / "actual-image-curvature-fourform-grade10-full38-allcharge-selected8-rank-v2.json").relative_to(ROOT))]
    n1 = bound[str((P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n1-ambient-independent-v1.json").relative_to(ROOT))]
    n3 = bound[str((P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n3-ambient-independent-v1.json").relative_to(ROOT))]
    controls = bound[str((P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-controls-independent-v1.json").relative_to(ROOT))]
    assert n1["complete_raw_target_weight_columns"] == 636
    assert n3["complete_raw_target_weight_columns"] == 24484
    assert n1["six_row_response_rank"] == n3["six_row_response_rank"] == 0
    assert len(controls["controls"]) == 2
    assert all(any(Fraction(x) for pair in control["six_literal_row_values"] for x in pair)
               for control in controls["controls"])
    branches = {}
    for sign in ("plus", "minus"):
        rows = [[Fraction(x) for x in row] for row in target["branches"][sign]["exact_selected8_rows"]]
        assert len(rows) == 6 and all(len(row) == 8 for row in rows)
        pivots, null = rref_nullspace(rows, 8)
        assert len(pivots) == 6 and len(null) == 2
        reported = [[Fraction(x) for x in row] for row in
                    binder["branches"][sign]["remaining_selected8_basis"]]
        assert null == reported
        assert all(sum(a*b for a,b in zip(row, vector)) == 0
                   for row in rows for vector in null)
        witness = [[Fraction(x) for x in row] for row in
                   allcharge["branches"][sign]["exact_witness_matrix_integer_scaled"]]
        assert len(witness) == 8 and all(len(row) == 8 for row in witness)
        image = [[sum(witness[i][j] * null[k][j] for j in range(8))
                  for k in range(2)] for i in range(8)]
        image_pivots, _ = rref_nullspace(image, 2)
        assert len(image_pivots) == 2
        assert binder["branches"][sign]["full_intrinsic_fhat_rank_on_remaining_two"] == 2
        branches[sign] = {"raw_h4_row_pivots": pivots,
                          "necessary_source_dimension_after_h4": len(null),
                          "intrinsic_full_charge_fhat_rank_on_kernel": len(image_pivots),
                          "exact_nullspace_basis": [[str(x) for x in row] for row in null]}
    report = {
        "schema": "p06-grade10-selected8-h4-six-row-binder-independent-v1",
        "passed": True,
        "producer_sha256": sha(PRODUCER),
        "bound_input_sha256": binder["input_sha256"],
        "ambient_h3_full_raw_columns_per_row": 25120,
        "six_literal_rows": [[0, output] for output in OUTPUTS],
        "branches": branches,
        "scope": "Independent exact 6x8 RREF nullspace and full-charge Fhat restriction "
                 "after six correction-clean h4 rows, with complete N1/N3 raw basis "
                 "replay and unrestricted positive controls bound. The selected necessary "
                 "source dimension is two and full intrinsic Fhat rank remains two. "
                 "This does not prove selector compatibility or a no-go theorem.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
