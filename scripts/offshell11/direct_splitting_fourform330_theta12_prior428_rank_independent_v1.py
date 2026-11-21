#!/usr/bin/env python3
"""Independent full-row rank and projected-kernel replay for the 428-row gate."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def read(name):
    data = json.loads((BASE / name).read_text())
    assert data["passed"], name
    return data


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def modular_rank(matrix, prime):
    a = [[int(x.numerator % prime) * pow(x.denominator, -1, prime) % prime
          for x in row] for row in matrix]
    pivot = 0
    for col in range(len(a[0])):
        found = next((i for i in range(pivot, len(a)) if a[i][col]), None)
        if found is None:
            continue
        a[pivot], a[found] = a[found], a[pivot]
        inv = pow(a[pivot][col], -1, prime)
        for i in range(pivot + 1, len(a)):
            factor = a[i][col] * inv % prime
            if factor:
                a[i] = [(x - factor * y) % prime for x, y in zip(a[i], a[pivot])]
        pivot += 1
        if pivot == len(a):
            break
    return pivot


def verify_span(name, columns, record):
    pivots = record["pivot_columns"]
    rows = record["pivot_rows"]
    n = len(pivots)
    assert len(rows) == n
    submatrix = [[columns[j][i] for j in pivots] for i in rows]
    assert modular_rank(submatrix, 65521) == n
    text = (BASE / f"theta12_prior_selected_{name}_rank_output_v1.tsv").read_text().splitlines()
    remaining = [j for j in range(len(columns)) if j not in set(pivots)]
    assert text[0] == f"{n} {len(remaining)}"
    solution = [[Fraction(x) for x in line.split()] for line in text[1:]]
    assert len(solution) == n and all(len(row) == len(remaining) for row in solution)
    for k, j in enumerate(remaining):
        active = [(pivots[t], solution[t][k]) for t in range(n) if solution[t][k]]
        for i in range(428):
            assert columns[j][i] == sum(weight * columns[c][i] for c, weight in active)
    return len(remaining) * 428


def main():
    nuisance = read("theta12_j6_j8_fixed2_joint_matrix_v1.json")
    sources = read("theta12_j6_j8_whole38_joint_matrix_v1.json")
    kernel = read("theta12_j6_j8_whole38_exact_selected_kernel_v1.json")
    primary = read("theta12_prior428_selected_kernel_completeness_v1.json")
    corrections = [[q(x) for x in col] for col in nuisance["nuisance_columns"]]
    source_columns = [[q(x) for x in col] for col in sources["source_columns"]]
    assert len(corrections) == 235 and len(source_columns) == 38
    assert all(len(col) == 428 for col in corrections + source_columns)
    nchecks = verify_span("nuisance", corrections, primary["nuisance"])
    jchecks = verify_span("joined", corrections + source_columns, primary["joined"])
    assert nchecks == 61 * 428 and jchecks == 79 * 428
    assert primary["nuisance"]["rank"] == 174
    assert primary["joined"]["rank"] == 194

    joined = corrections + source_columns
    saved = kernel["full_domain_vector_sparse_rows"]
    assert len(saved) == 18
    for vector in saved:
        terms = [(int(i), q(value)) for i, value in vector]
        assert any(i >= 235 for i, _ in terms)
        for row in range(428):
            assert sum(weight * joined[i][row] for i, weight in terms) == 0
    source_vectors = [[q(next((value for index, value in row if int(index) == j), [0, 1]))
                       for j in range(38)]
                      for row in kernel["source_component_sparse_rows"]]
    assert len(source_vectors) == 18
    assert modular_rank(source_vectors, 65521) == 18
    assert 38 - (194 - 174) == 18

    report = {
        "schema": "strict330-prior428-rank-independent-v1",
        "passed": True,
        "nuisance_rank": 174,
        "joined_rank": 194,
        "projected_source_kernel_dimension": 18,
        "nuisance_nonpivot_full_row_checks": nchecks,
        "joined_nonpivot_full_row_checks": jchecks,
        "saved_kernel_full_row_zero_checks": 18 * 428,
        "scope": "Independent exact replay of all saved nonpivot full-row span identities, modular lower minors and eighteen saved full-domain zero vectors. This certifies the prior selected 428-row projected source-kernel dimension, not full first-lift sufficiency.",
        "input_sha256": {str((BASE / name).relative_to(ROOT)): sha256((BASE / name).read_bytes()).hexdigest()
                         for name in ("theta12_j6_j8_fixed2_joint_matrix_v1.json",
                                      "theta12_j6_j8_whole38_joint_matrix_v1.json",
                                      "theta12_j6_j8_whole38_exact_selected_kernel_v1.json",
                                      "theta12_prior428_selected_kernel_completeness_v1.json",
                                      "theta12_prior_selected_nuisance_rank_output_v1.tsv",
                                      "theta12_prior_selected_joined_rank_output_v1.tsv")},
    }
    path = BASE / "theta12_prior428_selected_kernel_completeness_independent_v1.json"
    assert not path.exists()
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(path, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
