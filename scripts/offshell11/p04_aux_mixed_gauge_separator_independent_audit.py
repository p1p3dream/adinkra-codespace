#!/usr/bin/env python3
"""Independent exact left-separator and dense-gamma gauge-row audit."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_gauge_linear_screen as screen
import p04_aux_mixed_y_gauge_independent_audit as dense


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
TARGET = BASE / "gauge_separator.json"
LINEAR = BASE / "gauge_linear_screen.json"
OUT = BASE / "gauge_separator_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    saved = json.loads(TARGET.read_text())
    linear = json.loads(LINEAR.read_text())
    assert saved["passed"] and linear["passed"]
    assert linear["first_inconsistent_prefix_length"] == 7
    frozen = json.loads(screen.FROZEN.read_text())
    rhs = [Fraction(int(x), 32) for g in frozen["groups"]
           for x in g["frozen_numerator_coordinates"]] + [Fraction(0)] * 7
    columns = [[Fraction(x) for g in frozen["groups"] for x in g[field]]
               for field in ("gauge_left_coordinates", "gauge_right_coordinates")]
    for name, relative in screen.FILES:
        report = json.loads((ROOT / relative).read_text())
        for index in range(report["candidate_compositions"]):
            columns.append([Fraction(x) for g in report["groups"]
                            for x in g["candidate_coordinates"][index]])
    assert len(columns) == 70 and all(len(c) == 37 for c in columns)
    witnesses = [tuple(v) for v in saved["first_seven_unsym_rows"]]
    rows = [[c[i] for c in columns] for i in range(37)]
    for witness in witnesses:
        rows.append([Fraction(v) for v in screen.candidate_row(*witness)])
    assert len(rows) == 44 and all(len(r) == 70 for r in rows)
    left = [int(saved["primitive_left_separator_nonzero_entries"].get(str(i), 0))
            for i in range(44)]
    assert sum(bool(x) for x in left) == 40
    residual = [sum(left[i] * rows[i][j] for i in range(44)) for j in range(70)]
    assert residual == [0] * 70
    frozen_value = sum(left[i] * rhs[i] for i in range(44))
    assert frozen_value == -1620 == int(saved["separator_on_frozen"])
    assert sum(left[i] * rows[i][0] for i in range(37)) == 0

    # Rebuild selected unsym rows from dense gamma matrices rather than the
    # producer's signed-permutation Y contraction. These include all six
    # irreps and the off-diagonal symmetric hook orientation.
    unit_checks = []
    offsets = {name: 2 + sum(json.loads((ROOT / rel).read_text())["candidate_compositions"]
                             for prior, rel in screen.FILES[:index])
               for index, (name, _) in enumerate(screen.FILES)}
    for witness_index in (0, 6):
        alpha, beta, eps, u, s = witnesses[witness_index]
        for name, relative in screen.FILES:
            report = json.loads((ROOT / relative).read_text())
            n = report["candidate_compositions"]
            # First and last operators catch order, dual metric, and hook
            # orientation without recomputing all 68 expensive columns.
            for local in sorted({0, n - 1}):
                if name.startswith("form"):
                    width = 6
                    height = 2
                elif name == "hook1":
                    width = 24
                    height = 1
                else:
                    width = 4
                    height = 1
                assert n == width * height
                matrix = [[int(i * width + j == local) for j in range(width)]
                          for i in range(height)]
                direct, _ = dense.manual_cell(alpha, beta, eps, u, s, {name: matrix})
                observed = int(rows[37 + witness_index][offsets[name] + local])
                assert direct == observed, (witness_index, name, local, direct, observed)
                unit_checks.append([witness_index, name, local, direct])

    solution = json.loads(dense.SOLUTION.read_text())
    denominator = solution["common_denominator"]
    assert denominator == 38720
    coefficients = {entry["irrep"]:
                    [[int(Fraction(v) * denominator) for v in row]
                     for row in entry["coefficient_matrix"]]
                    for entry in solution["per_irrep"]}
    canonical = []
    for index in (0, 6):
        alpha, beta, eps, u, s = witnesses[index]
        value, _ = dense.manual_cell(alpha, beta, eps, u, s, coefficients)
        assert value == sum(int(rows[37 + index][j]) * coefficients[name][kind][order]
                            for name, relative in screen.FILES
                            for kind in range(len(coefficients[name]))
                            for order in range(len(coefficients[name][kind]))
                            for j in [offsets[name] + kind * len(coefficients[name][kind]) + order])
        canonical.append([index, value])
    assert canonical[0][1] == 392040 and canonical[1][1] == 380160

    mutated = [list(r) for r in rows]
    pivot = next(i for i in range(44) if left[i])
    mutated[pivot][0] += 1
    assert sum(left[i] * mutated[i][0] for i in range(44)) == left[pivot]
    receipt = {
        "schema": "p04-aux-mixed-gauge-separator-independent-audit-v1",
        "passed": True,
        "left_support": 40,
        "annihilated_columns": len(columns),
        "frozen_value": str(frozen_value),
        "dense_gamma_unit_checks": unit_checks,
        "dense_gamma_canonical_checks": canonical,
        "one_cell_mutation_detected": True,
        "scope": "Seven-row exact inconsistency for six listed irreps with fixed old gauge and minimal auxiliary gauge K_A=im(X K_psi). Other auxiliary irreps or larger gauge graphs remain open.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (TARGET, LINEAR, screen.FROZEN, dense.SOLUTION)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
