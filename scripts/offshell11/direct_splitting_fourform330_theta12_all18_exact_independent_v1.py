#!/usr/bin/env python3
"""Independent exact certificate replay for the 18-source relaxed quotient."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def get(name):
    data = json.loads((BASE / name).read_text())
    assert data["passed"], name
    return data


def rational(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def rank4(rows):
    a = [row[:] for row in rows]
    r = 0
    for c in range(len(a[0])):
        i = next((i for i in range(r, len(a)) if a[i][c]), None)
        if i is None:
            continue
        a[r], a[i] = a[i], a[r]
        pivot = a[r][c]
        for j in range(r + 1, len(a)):
            if a[j][c]:
                factor = a[j][c] / pivot
                a[j] = [x - factor * y for x, y in zip(a[j], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def main():
    old = get("theta12_j6_j8_fixed2_joint_matrix_v1.json")
    append = get("theta12_six_full_j7_j8_append_checkpoint_v1.json")
    high = get("theta12_j8_j9_j10_six_coupled_mod_v1.json")
    missing = get("theta12_six_full_relaxed_complete_mod_v1.json")
    all18 = get("theta12_all18_complete_source_response_v1.json")
    six = get("theta12_six_full_relaxed_exact_quotient_v1.json")
    primary = get("theta12_all18_relaxed_exact_quotient_v1.json")

    corrections = (
        [[rational(x) for x in column + extra] + [Fraction(0)] * 156
         for column, extra in zip(old["nuisance_columns"], append["old_append"])]
        + [[rational(x) for x in column[:428] + extra + column[428:]]
           for column, extra in zip(high["highgrade_column_rows"], append["high_append"])]
        + [[rational(x) for x in column] for column in missing["new_missing_columns"]]
    )
    sources = [[rational(x) for x in column] for column in all18["complete_source_columns"]]
    scalars = [[rational(x) for x in row] for row in all18["four_scalar_rows"]]
    assert len(corrections) == 513 and len(sources) == 18
    assert all(len(column) == 1172 for column in corrections + sources)
    assert len(scalars) == 4 and all(len(row) == 18 for row in scalars)

    duals = [{int(i): rational(x) for i, x in entries}
             for entries in six["four_dual_sparse_rows"]]
    assert len(duals) == 4
    for dual in duals:
        assert all(sum(weight * column[i] for i, weight in dual.items()) == 0
                   for column in corrections)
    response = [[sum(weight * column[i] for i, weight in dual.items())
                 for column in sources] for dual in duals]
    assert rank4(response) == 4

    lines = (BASE / "theta12_all18_exact_quotient_output_v1.tsv").read_text().splitlines()
    assert lines[0] == "420 111"
    solution = [[Fraction(x) for x in line.split()] for line in lines[1:]]
    assert len(solution) == 420 and all(len(row) == 111 for row in solution)
    pivots = six["pivot_correction_columns"]
    assert len(pivots) == 420
    kernel = [[rational(x) for x in row] for row in primary["source_quotient_kernel_vectors"]]
    assert len(kernel) == 14 and rank4(kernel) == 14
    for relation in kernel:
        weights = [sum(relation[j] * solution[k][93 + j] for j in range(18))
                   for k in range(420)]
        active = [(pivots[k], value) for k, value in enumerate(weights) if value]
        for i in range(1172):
            lhs = sum(relation[j] * sources[j][i] for j in range(18))
            rhs = sum(value * corrections[column][i] for column, value in active)
            assert lhs == rhs, (i, lhs, rhs)
        assert all(sum(relation[j] * scalar[j] for j in range(18)) == 0
                   for scalar in scalars)

    report = {
        "schema": "strict330-theta10-all18-relaxed-exact-independent-v1",
        "passed": True,
        "target_rows": 1172,
        "correction_columns": 513,
        "source_columns": 18,
        "dual_correction_zero_checks": 4 * 513,
        "dual_response_rank": 4,
        "independent_relations_in_correction_image": 14,
        "relation_full_row_equalities": 14 * 1172,
        "relation_scalar_zero_checks": 14 * 4,
        "source_quotient_rank": 4,
        "scope": "Independent exact arithmetic replay of the saved 513-column relaxed matrix, four annihilating target duals, 18 source responses and 14 source relations. The source-response physical transport and earlier selected-kernel completeness are separate provenance questions.",
        "input_sha256": {str((BASE / name).relative_to(ROOT)): sha256((BASE / name).read_bytes()).hexdigest()
                         for name in ("theta12_j6_j8_fixed2_joint_matrix_v1.json",
                                      "theta12_six_full_j7_j8_append_checkpoint_v1.json",
                                      "theta12_j8_j9_j10_six_coupled_mod_v1.json",
                                      "theta12_six_full_relaxed_complete_mod_v1.json",
                                      "theta12_all18_complete_source_response_v1.json",
                                      "theta12_six_full_relaxed_exact_quotient_v1.json",
                                      "theta12_all18_relaxed_exact_quotient_v1.json",
                                      "theta12_all18_exact_quotient_output_v1.tsv")},
    }
    path = BASE / "theta12_all18_relaxed_exact_independent_v1.json"
    assert not path.exists()
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(path, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
