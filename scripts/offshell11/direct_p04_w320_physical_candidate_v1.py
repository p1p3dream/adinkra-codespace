#!/usr/bin/env python3
"""Solve and replay the corrected W320-only physical first-jet envelope."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import direct_p04_w320_mixed_joint_raw87_separator_v1 as old
import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_splitting_p04_w320_projected_gauge_rank_search import projected, source_labels

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SCAN = BASE / "w320_physical_scalar_gauge_scan_v1.json"
OUT = BASE / "w320_physical_candidate_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(rows):
    matrix = [[Fraction(value) for value in row] for _, row in rows]
    pivots = []
    rank = 0
    for column in range(87):
        target = next((i for i in range(rank, len(matrix))
                       if matrix[i][column]), None)
        if target is None:
            continue
        matrix[rank], matrix[target] = matrix[target], matrix[rank]
        divisor = matrix[rank][column]
        matrix[rank] = [value / divisor for value in matrix[rank]]
        for i in range(len(matrix)):
            if i != rank and matrix[i][column]:
                factor = matrix[i][column]
                matrix[i] = [a - factor * b for a, b in
                             zip(matrix[i], matrix[rank])]
        pivots.append(column)
        rank += 1
        if rank == len(matrix):
            break
    assert rank == len(rows) == 35
    coefficients = {column: matrix[i][-1] for i, column in enumerate(pivots)
                    if matrix[i][-1]}
    assert all(sum(coefficient * Fraction(row[column])
                   for column, coefficient in coefficients.items()) ==
               Fraction(row[-1]) for _, row in rows)
    return pivots, coefficients


def main():
    assert not OUT.exists()
    scan = json.loads(SCAN.read_text())
    assert scan["passed"] and scan["contradiction"] is None
    selected = scan["selected_rows"]
    pivots, coefficients = solve(selected)
    assert set(i for i in coefficients if i >= 69) == set(range(69, 87, 2))
    solution = json.loads(old.SOLUTION.read_text())
    old_coefficients = {item["irrep"]:
                        [[int(Fraction(value) * old.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
                        for item in solution["per_irrep"]}
    labels = source_labels()
    layout = json.loads(old.LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * (175 * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, value) for i, value in enumerate(bf) if value]
    functional_nonzero = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        value = sum(v * projected(unit)[j] for j, v in bf_nonzero)
        if value:
            functional_nonzero.append((i, value))

    @lru_cache(maxsize=None)
    def residual(name, copy, index, charge):
        row = old.reverse_row(name, copy, index, charge, labels,
                              old_coefficients, bf_nonzero,
                              functional_nonzero)
        return sum(value * row[column] for column, value in
                   coefficients.items()) - row[-1]

    counts = {}
    first_failure = None
    for name in ("form0", "form1", "form2", "form3", "hook1",
                 "hook2", "hook3"):
        copies = (0, 1) if name in ("form1", "form2", "form3") else (0,)
        tested = 0
        for copy in copies:
            for index in range(1 if name == "form0" else len(gate.INDEX[name])):
                terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                         if name in ("hook2", "hook3") else [(index, 1)])
                for charge in range(32):
                    value = sum(weight * residual(name, copy, j, charge)
                                for j, weight in terms)
                    tested += 1
                    if value:
                        first_failure = [name, copy, index, charge, str(value)]
                        break
                if first_failure:
                    break
            if first_failure:
                break
        counts[name] = tested
        print("physical", name, tested, first_failure, flush=True)
        if first_failure:
            break
    gauge_checked = 0
    gauge_failure = None
    if first_failure is None:
        for alpha in range(32):
            for beta in range(32):
                for epsilon in range(32):
                    value = Fraction(0)
                    scalar_beta, scalar_sign = gate.form_pair((0,), epsilon)
                    if scalar_beta == beta:
                        value += scalar_sign * residual("form0", 0, 0, alpha)
                    for name in ("form1", "form2", "form3", "hook1",
                                 "hook2", "hook3"):
                        for copy, index, weight in gate.sources(
                                name, epsilon, beta):
                            value += weight * residual(name, copy, index,
                                                       alpha)
                    gauge_checked += 1
                    if value:
                        gauge_failure = [alpha, beta, epsilon, str(value)]
                        break
                if gauge_failure:
                    break
            if gauge_failure:
                break
    report = {
        "schema": "direct-p04-w320-physical-candidate-v1",
        "passed": first_failure is None and gauge_failure is None,
        "selected_exact_rank": len(pivots),
        "pivot_columns": pivots,
        "nonzero_coefficients": len(coefficients),
        "coefficient_vector": [[i, str(value)] for i, value in
                               sorted(coefficients.items())],
        "derivative_return_product_matrix_rank": 1,
        "physical_generator_charge_rows_checked": counts,
        "first_physical_residual": first_failure,
        "gauge_rows_checked": gauge_checked,
        "first_gauge_residual": gauge_failure,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SCAN, old.SOLUTION, old.LAYOUT,
                                      source, Path(old.__file__), Path(__file__))},
        "scope": "Exact W320-only 87-column first-jet outer-envelope candidate at p=e0 and one spatial old-A3 output. Physical hook2/3 generator and all minimal old-gauge tests are replayed. A rank-one derivative-return block alone does not prove full polynomial factorization or closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["passed"], counts, gauge_checked,
          first_failure, gauge_failure)


if __name__ == "__main__":
    main()
