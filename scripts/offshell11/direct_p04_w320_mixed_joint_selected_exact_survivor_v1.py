#!/usr/bin/env python3
"""Exact replay of a mixed W320 survivor on the selected joint gauge slice."""

import functools
import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_mixed_constant_source_basis_v1 import constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, raw_source, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
OUT = BASE / "w320_mixed_joint_selected_exact_survivor_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
DEN = 38720


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_exact(rows):
    basis = {}
    for original in rows:
        row = [Fraction(value) for value in original]
        for pivot in sorted(basis):
            if row[pivot]:
                factor = row[pivot]
                row = [value - factor * saved for value, saved in zip(row, basis[pivot])]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            factor = row[pivot]
            basis[pivot] = [value / factor for value in row]
    return len(basis), sorted(basis)


def main():
    assert not OUT.exists()
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert preflight["passed"] and solution["passed"]
    assert preflight["selected_gauge_rows_checked"] == 31744
    assert preflight["selected_reverse_rows"] == 8
    assert preflight["modular_rank"] == 19 and preflight["first_augmented_pivot"] is None
    coefficients = {
        7: -39402, 8: -17820, 13: -145530, 14: -187110,
        25: 1320, 26: 14520, 27: 33000,
        31: -9900, 32: -13860, 33: -9900,
        61: -1023, 62: -660, 77: -2640, 79: -27720,
    }
    assert len(coefficients) == 14
    selected = [item["row"] for item in preflight["pivot_rows"]]
    assert len(selected) == 19
    rank, pivots = rank_exact(selected)
    assert rank == 19 and 87 not in pivots
    for row in selected:
        assert sum(value * row[index] for index, value in coefficients.items()) == row[-1]
    labels = source_labels()
    assert len(labels) == 69
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw,
              offset + 4 * ((0 * 231 + 175) * 352 + index))[0]
              for index in range(352)]
    bf_nonzero = [(index, value) for index, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    functional = []
    for index in range(352):
        unit = [0] * 352
        unit[index] = 1
        projected_unit = projected(unit)
        functional.append(sum(value * projected_unit[j]
                              for j, value in bf_nonzero))
    functional_nonzero = [(i, value) for i, value in enumerate(functional) if value]
    old_coefficients = {item["irrep"]: [[int(Fraction(value) * DEN) for value in row]
                                         for row in item["coefficient_matrix"]]
                        for item in solution["per_irrep"]}

    @functools.lru_cache(maxsize=None)
    def archived_old_return(name, copy, index, charge):
        orders = (gate.FORM_ORDERS if name.startswith("form") else
                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
        total = 0
        for q, order in enumerate(orders):
            coefficient = old_coefficients[name][copy][q]
            if not coefficient:
                continue
            for target_index, value in bf_nonzero:
                u, spin = divmod(target_index, 32)
                got, sign = gate.y_word(name, index, order, u)[charge]
                if got == spin:
                    total += coefficient * sign * value
        return total

    @functools.lru_cache(maxsize=None)
    def constant_return(index, charge):
        return response(constant_source("form3", index, charge), (3, 4, 5), 0)[0]

    gauge_rows = nonzero_old = nonzero_new = max_abs_residual = 0
    for alpha, beta, epsilon in itertools.product(range(32), repeat=3):
        if gate.form_pair((0,), epsilon)[0] == beta:
            continue
        added = 0
        for index, value in coefficients.items():
            if index < 69:
                raw = raw_source(labels[index], alpha, beta, epsilon)
                added += value * sum(functional_value * raw[k]
                                     for k, functional_value in functional_nonzero)
            else:
                copy = 0 if index == 77 else 1
                added += value * sum(source_value * constant_return(j, alpha)
                                     for source_copy, j, source_value
                                     in gate.sources("form3", epsilon, beta)
                                     if source_copy == copy)
        old = 0
        for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3"):
            for copy, index, source_value in gate.sources(name, epsilon, beta):
                old += source_value * archived_old_return(name, copy, index, alpha)
        residual = added + old
        max_abs_residual = max(max_abs_residual, abs(residual))
        assert residual == 0, (alpha, beta, epsilon, residual)
        gauge_rows += 1
        nonzero_old += bool(old)
        nonzero_new += bool(added)
    assert gauge_rows == 31744 and max_abs_residual == 0
    result = {
        "schema": "direct-p04-w320-mixed-joint-selected-exact-survivor-v1",
        "passed": True,
        "selected_exact_pivot_row_rank": rank,
        "selected_exact_pivot_columns": pivots,
        "selected_reverse_rows": 8,
        "selected_old_gauge_rows_replayed_exactly": gauge_rows,
        "nonzero_archived_old_path_gauge_rows": nonzero_old,
        "nonzero_added_path_gauge_rows": nonzero_new,
        "max_abs_exact_joint_gauge_residual": max_abs_residual,
        "sparse_coefficient_vector": [[index, value] for index, value in coefficients.items()],
        "coefficient_interpretation": "Rows use 11 P320-cleared return columns and the archived old path multiplied by 38720. The sparse vector solves the eight selected reverse rows and every selected gauge row exactly. It is a linear outer-envelope vector; full bilinear factorization, other rows and higher-degree terms are not claimed.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PREFLIGHT, SOLUTION, LAYOUT, old_source,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "Exact survivor on eight selected form3 reverse rows plus 31,744 old-gauge rows, all at p=e0, one spatial old-A3 target and one return charge. Scalar-active gauge seeds, other return charges/targets, remaining reverse rows, factorization and full closure remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), rank, gauge_rows, max_abs_residual)


if __name__ == "__main__":
    main()
