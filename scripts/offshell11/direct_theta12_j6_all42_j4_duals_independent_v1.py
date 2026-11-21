#!/usr/bin/env python3
"""Exact independent dot-product replay of five selected j6 target duals."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from direct_theta12_j6_all42_selected_independent_v1 import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
DUALS = BASE / "theta12_j6_all42_j4_duals_v1.json"
JOIN = BASE / "theta12_j6_all42_selected_join_v1.json"
JOIN_AUDIT = BASE / "theta12_j6_all42_selected_independent_v1.json"
SCALAR = BASE / "theta12_full_j5_exact_survivor_scalar_v1.json"
PREADJOINT = BASE / "theta12_k7_preadjoint_radical_identity_independent_v1.json"
PHYSICAL = BASE / "theta12_j6_guided_expanded_independent_v1.json"
OUT = BASE / "theta12_j6_all42_j4_duals_independent_v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def f(pair):
    return Fraction(*pair)


def main():
    assert not OUT.exists()
    data = {path: json.loads(path.read_text()) for path in
            (DUALS, JOIN, JOIN_AUDIT, SCALAR, PREADJOINT, PHYSICAL)}
    assert all(x["passed"] for x in data.values())
    for name, digest in data[DUALS]["bindings"].items():
        assert sha(ROOT / name) == digest
    joined = data[JOIN]
    audited = data[JOIN_AUDIT]
    assert (audited["selected_null_rank"], audited["selected_joint_rank"],
            audited["j4_scalar_rank_after_selected_rows"]) == (3, 10, 0)
    columns = [[f(x) for x in col] for col in
               joined["selected_null_columns"] + joined["selected_source_columns"]]
    assert len(columns) == 50 and all(len(col) == 32 for col in columns)
    selected = data[DUALS]["selected_target_rows"]
    pivots = data[DUALS]["pivot_domain_columns"]
    assert len(selected) == len(pivots) == 10 and rank(
        [[columns[c][r] for r in selected] for c in pivots]) == 10
    scalar = [[f(x) for x in row] for row in data[SCALAR]["scalar_rows"]]
    assert data[DUALS]["scalar_real_row_indices"] == [4, 6, 8, 10, 12]
    assert all(not any(scalar[i]) for i in [5, 7, 9, 11, 13])
    duals = [[f(x) for x in row] for row in data[DUALS]["dual_coefficients"]]
    assert len(duals) == 5 and all(len(row) == 10 for row in duals)
    assert rank(duals) == 5
    for d, scalar_index in zip(duals, [4, 6, 8, 10, 12]):
        for column_index, column in enumerate(columns):
            pullback = sum(weight * column[row] for weight, row in zip(d, selected))
            required = Fraction(0) if column_index < 8 else scalar[scalar_index][column_index - 8]
            assert pullback == required
    mutation_slot = next((i for i in range(10) if any(dual[i] for dual in duals)))
    mutated_column = list(columns[pivots[0]])
    mutated_column[selected[mutation_slot]] += 1
    assert any(sum(weight * mutated_column[row] for weight, row in zip(dual, selected))
               != (Fraction(0) if pivots[0] < 8 else scalar[scalar_index][pivots[0] - 8])
               for dual, scalar_index in zip(duals, [4, 6, 8, 10, 12]))
    assert all(x["radical_beta_preadjoint_nonzero"] == 0
               for x in data[PREADJOINT]["sectors"])
    assert data[PHYSICAL]["independent_physical_action_cell"]["projected_preadjoint_value"] == [-7744, 0]
    report = {
        "schema": "direct-theta12-j6-all42-j4-duals-independent-v1",
        "passed": True,
        "selected_target_rows": selected,
        "pivot_domain_columns": pivots,
        "selected_target_rank": 10,
        "dual_rank": 5,
        "dual_supports": [sum(bool(x) for x in row) for row in duals],
        "verified_exact_dual_column_identities": 250,
        "prior_correction_null_annihilations": 40,
        "j4_scalar_source_pullback_equalities": 210,
        "j4_scalar_imaginary_rows_zero": True,
        "single_cell_mutation_detected": True,
        "k7_preadjoint_zero_all_external_branches": True,
        "independent_original_physical_cell": [-7744, 0],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in data},
        "scope": "Five exact rational target duals on 16 selected j6 masks annihilate every prior correction-null direction and pull back to all five real j4 scalar rows on the 42D lower-liftable source space. The selected covector difference annihilates k7 corrections preadjointly for all four branches. This is a necessary first-lift obstruction to j4 scalar on this certified source space, not a full j6 target or other scalar-grade result."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
