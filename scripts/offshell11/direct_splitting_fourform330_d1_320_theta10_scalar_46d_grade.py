#!/usr/bin/env python3
"""Freeze one complete scalar target grade on the exact 46D necessary lift kernel."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json

from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import (
    BASE, ROOT, determinant, pair, q, row_rank,
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("grade", type=int, choices=range(4, 9))
    args = parser.parse_args()
    grade = args.grade
    partial = json.loads((BASE / "theta10_remaining_scalar_46d.json").read_text())
    target = partial["by_radical_degree"][grade - 3]
    assert target["radical_degree"] == grade
    prefix = f"theta10_scalar_all_j{grade}_"
    # The exact source basis may omit branch/copy combinations. The all-grade
    # producer declares exactly the relevant missing sectors for each grade.
    required = [name for name in partial["bindings"] if name.startswith(prefix)]
    if any(name.startswith(prefix) for name in partial["missing_sectors"]):
        raise AssertionError("grade sector batch incomplete")
    assert required
    rows = [[q(value) for value in row]
            for row in target["real_imag_rows_on_46"]]
    rank, independent, pivots = row_rank(rows)
    minor = determinant([[rows[i][column] for column in pivots]
                         for i in independent]) if rank else Fraction(1)
    assert minor
    gate = BASE / "theta10_whole50_full_j4_gate_v3.json"
    relation = BASE / "theta10_j0123_lift_relation_basis.json"
    target_path = BASE / "theta10_scalar_target_all17_physical_pivots.json"
    bindings = {str(path.relative_to(ROOT)): digest(path)
                for path in (gate, relation, target_path,
                             *(BASE / name for name in required))}
    report = {
        "schema": "direct-splitting-fourform330-theta10-scalar-46d-grade-v1",
        "passed": True,
        "radical_degree": grade,
        "necessary_leading_space_dimension": 46,
        "necessary_leading_basis_rank": partial["leading_basis_rank"],
        "leading_source_vectors": partial["leading_source_vectors"],
        "scalar_target_invariant_dimension": target["invariant_dimension"],
        "scalar_real_imag_rows_on_46": target["real_imag_rows_on_46"],
        "scalar_rank": rank,
        "rank_minor_rows": independent,
        "rank_minor_columns": pivots,
        "rank_minor_determinant": pair(minor),
        "relevant_sector_files": required,
        "bindings": bindings,
        "boundary": "One target-grade scalar image on the exact 46D j0..4 necessary first-lift kernel. The j5+ lift equations, C_sigma, Fhat and physical quotient remain open.",
    }
    out = BASE / f"theta10_j{grade}_scalar_46d_v1.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "rank": rank,
                      "minor": pair(minor)}))


if __name__ == "__main__":
    main()
