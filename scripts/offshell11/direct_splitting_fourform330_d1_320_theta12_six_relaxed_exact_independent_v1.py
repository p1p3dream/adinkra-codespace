#!/usr/bin/env python3
"""Independent exact verification of the relaxed six-source quotient receipt."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def load(name):
    path = BASE / name
    data = json.loads(path.read_text())
    assert data["passed"], name
    return data


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def rank(rows):
    matrix = [row[:] for row in rows]
    if not matrix:
        return 0
    pivot_row = 0
    for column in range(len(matrix[0])):
        pivot = next((i for i in range(pivot_row, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[pivot_row], matrix[pivot] = matrix[pivot], matrix[pivot_row]
        factor = matrix[pivot_row][column]
        matrix[pivot_row] = [x / factor for x in matrix[pivot_row]]
        for i in range(pivot_row + 1, len(matrix)):
            factor = matrix[i][column]
            if factor:
                matrix[i] = [a - factor * b for a, b in zip(matrix[i], matrix[pivot_row])]
        pivot_row += 1
        if pivot_row == len(matrix):
            break
    return pivot_row


def main():
    old = load("theta12_j6_j8_fixed2_joint_matrix_v1.json")
    checkpoint = load("theta12_six_full_j7_j8_append_checkpoint_v1.json")
    high = load("theta12_j8_j9_j10_six_coupled_mod_v1.json")
    missing = load("theta12_six_full_relaxed_complete_mod_v1.json")
    source = load("theta12_j6_j8_whole38_joint_matrix_v1.json")
    defect = load("theta10_six_highgrade_momentum_v1.json")
    primary = load("theta12_six_full_relaxed_exact_quotient_v1.json")

    corrections = (
        [[q(x) for x in col + append] + [Fraction(0)] * 156
         for col, append in zip(old["nuisance_columns"], checkpoint["old_append"])]
        + [[q(x) for x in col[:428] + append + col[428:]]
           for col, append in zip(high["highgrade_column_rows"], checkpoint["high_append"])]
        + [[q(x) for x in col] for col in missing["new_missing_columns"]]
    )
    assert len(corrections) == 513 and all(len(col) == 1172 for col in corrections)

    low = {int(label): [q(x) for x in col]
           for label, col in zip(source["source_labels"], source["source_columns"])}
    sources = []
    for label, append in zip(range(44, 50), checkpoint["six_append"]):
        top = []
        for grade in ("9", "10"):
            block = defect["responses"][grade]
            sparse = {i: (q(re), q(im)) for i, re, im
                      in block["nonzero_by_free"][str(label)]}
            for i in range(block["targets"]):
                top.extend(sparse.get(i, (Fraction(0), Fraction(0))))
        sources.append(low[label] + [q(x) for x in append] + top)
    assert len(sources) == 6 and all(len(col) == 1172 for col in sources)

    duals = [{int(i): q(value) for i, value in row}
             for row in primary["four_dual_sparse_rows"]]
    assert len(duals) == 4
    for dual in duals:
        assert all(sum(weight * col[i] for i, weight in dual.items()) == 0
                   for col in corrections)
    responses = [[sum(weight * col[i] for i, weight in dual.items())
                  for col in sources] for dual in duals]
    assert responses == [[q(x) for x in row]
                         for row in primary["four_dual_source_responses"]]
    assert rank(responses) == 4

    solution = (BASE / "theta12_six_relaxed_exact_backsolve_output_v1.tsv").read_text().splitlines()
    assert solution[0] == "420 6"
    coefficients = [[Fraction(x) for x in line.split()] for line in solution[1:]]
    assert len(coefficients) == 420 and all(len(row) == 6 for row in coefficients)
    pivot_columns = primary["pivot_correction_columns"]
    assert len(pivot_columns) == 420
    survivors = [[q(x) for x in row] for row in primary["survivor_source_vectors"]]
    assert len(survivors) == 2 and rank(survivors) == 2
    for vector in survivors:
        correction_weights = [sum(vector[j] * coefficients[k][j] for j in range(6))
                              for k in range(420)]
        for i in range(1172):
            lhs = sum(vector[j] * sources[j][i] for j in range(6))
            rhs = sum(weight * corrections[pivot_columns[k]][i]
                      for k, weight in enumerate(correction_weights) if weight)
            assert lhs == rhs, (i, lhs, rhs)

    report = {
        "schema": "strict330-six-full-relaxed-exact-independent-v1",
        "passed": True,
        "correction_columns_checked": len(corrections),
        "source_columns_checked": len(sources),
        "target_rows_checked": 1172,
        "dual_correction_zero_checks": len(duals) * len(corrections),
        "dual_source_response_rank": rank(responses),
        "survivor_full_row_equalities": len(survivors) * 1172,
        "quotient_rank": 4,
        "scope": "Independent exact arithmetic replay of all four rational duals and two surviving source combinations against the complete saved 513-column relaxed matrix. Original physical transport of the missing 159 columns is not independently certified here.",
        "input_sha256": {str((BASE / name).relative_to(ROOT)): sha256((BASE / name).read_bytes()).hexdigest()
                         for name in ("theta12_j6_j8_fixed2_joint_matrix_v1.json",
                                      "theta12_six_full_j7_j8_append_checkpoint_v1.json",
                                      "theta12_j8_j9_j10_six_coupled_mod_v1.json",
                                      "theta12_six_full_relaxed_complete_mod_v1.json",
                                      "theta12_j6_j8_whole38_joint_matrix_v1.json",
                                      "theta10_six_highgrade_momentum_v1.json",
                                      "theta12_six_full_relaxed_exact_quotient_v1.json",
                                      "theta12_six_relaxed_exact_backsolve_output_v1.tsv")},
    }
    path = BASE / "theta12_six_full_relaxed_exact_independent_v1.json"
    assert not path.exists()
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(path, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
