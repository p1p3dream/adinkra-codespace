#!/usr/bin/env python3
"""Freeze the complete j3 scalar map on the exact 46D necessary lift kernel."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import (
    BASE, ROOT, determinant, pair, q, row_rank,
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    partial_path = BASE / "theta10_remaining_scalar_46d.json"
    partial = json.loads(partial_path.read_text())
    j3 = next(row for row in partial["by_radical_degree"]
              if row["radical_degree"] == 3)
    needed = [f"theta10_scalar_all_j3_k{k}_{branch}.json"
              for k in (3, 4, 5) for branch in ("36", "84p", "84n", "126")]
    assert all((BASE / name).exists() for name in needed)
    assert not any(name in partial["missing_sectors"] for name in needed)
    rows = [[q(value) for value in row] for row in j3["real_imag_rows_on_46"]]
    rank, independent, pivots = row_rank(rows)
    assert rank == 2 and len(rows) == 4
    minor = determinant([[rows[i][column] for column in pivots]
                         for i in independent])
    assert (independent, pivots, minor) == (
        [0, 2], [6, 7], Fraction(35362710831753068544, 52018441)
    )
    gate = BASE / "theta10_whole50_full_j4_gate_v3.json"
    relation = BASE / "theta10_j0123_lift_relation_basis.json"
    target = BASE / "theta10_scalar_target_all17_physical_pivots.json"
    bindings = {str(path.relative_to(ROOT)): digest(path)
                for path in (gate, relation, target, *(BASE / name for name in needed))}
    report = {
        "schema": "direct-splitting-fourform330-theta10-j3-scalar-46d-v1",
        "passed": True,
        "necessary_leading_space_dimension": 46,
        "necessary_leading_basis_rank": partial["leading_basis_rank"],
        "leading_source_vectors": partial["leading_source_vectors"],
        "j3_scalar_real_imag_rows_on_46": j3["real_imag_rows_on_46"],
        "j3_scalar_rank": rank,
        "rank_minor_rows": independent,
        "rank_minor_columns": pivots,
        "rank_minor_determinant": pair(minor),
        "target_pivot_masks": [20748288, 19783680],
        "bindings": bindings,
        "boundary": "Both j3 L330 scalar coordinates survive only the exact j0..4 necessary first-lift equations. The j5+ residual/correction blocks, full first lift, C_sigma, Fhat and physical quotient remain open.",
    }
    out = BASE / "theta10_j3_scalar_46d_v1.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "rank": rank,
                      "minor": pair(minor)}))


if __name__ == "__main__":
    main()
