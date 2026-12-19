#!/usr/bin/env python3
"""Exact full-charge reverse-only scan for mixed W320 degrees on form3 copy0."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import projected, insert_mod
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_a3_mixed_reverse_form3_copy0_slice_v1.json"
DERIVATIVE_SEPARATOR = BASE / "w320_a3_derivative_return_separator_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def constant_source(triple, charge):
    metric = 1
    for axis in triple:
        metric *= gate.ETA[axis]
    raw = [0] * 352
    for position, u in enumerate(triple):
        spin, sign = gate.word(gate.G, tuple(axis for axis in triple if axis != u))[charge]
        raw[32 * u + spin] += metric * (-1 if position % 2 else 1) * sign
    return projected(raw)


def determinant4(matrix):
    total = 0
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(4) for j in range(i + 1, 4))
        term = (-1 if inversions % 2 else 1)
        for i in range(4):
            term *= matrix[i][permutation[i]]
        total += term
    return total


def main():
    assert not OUT.exists()
    derivative = json.loads(DERIVATIVE_SEPARATOR.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert derivative["passed"] and solution["passed"]
    form3 = next(item for item in solution["per_irrep"] if item["irrep"] == "form3")
    coefficients = [8 * Fraction(value) for value in form3["coefficient_matrix"][0]]
    assert all(value.denominator == 1 for value in coefficients)
    coefficients = [int(value) for value in coefficients]
    assert coefficients == [30, 0, -78, -36, 0, 0]
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    target = (3, 4, 5)
    boson = 66 + list(itertools.combinations(range(11), 3)).index(target)
    assert boson == 175
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = []
        for beta in range(32):
            pairs = []
            for index in range(352):
                value = struct.unpack_from("<i", raw,
                    offset + 4 * ((beta * 231 + boson) * 352 + index))[0]
                if value:
                    pairs.append((index, value))
            assert len(pairs) == 3
            bf.append(pairs)
    exact_coefficients_times11 = [-3, -33, -75, 0, 0, 0, 6, 0]
    rank_basis = {}
    pivot_rows = []
    checks = nonzero_rows = max_abs_old = 0
    for alpha in range(32):
        for j, triple in enumerate(gate.INDEX["form3"]):
            constant = constant_source(triple, alpha)
            raw_orders = []
            projected_orders = []
            for order in gate.FORM_ORDERS:
                unprojected = [0] * 352
                for u in range(11):
                    spin, sign = gate.y_word("form3", j, order, u)[alpha]
                    unprojected[32 * u + spin] += sign
                raw_orders.append(unprojected)
                projected_orders.append(projected(unprojected))
            for beta in range(32):
                pairs = bf[beta]
                columns = [sum(value * projected_order[index]
                               for index, value in pairs)
                           for projected_order in projected_orders]
                columns += response(constant, target, beta)
                old_times8 = sum(coefficients[q] * sum(
                    value * raw_orders[q][index] for index, value in pairs)
                    for q in range(6))
                lhs = sum(value * column for value, column
                          in zip(exact_coefficients_times11, columns))
                assert lhs == 11 * old_times8, (alpha, beta, triple)
                row = columns + [old_times8]
                pivot = insert_mod(rank_basis, row)
                if pivot is not None:
                    pivot_rows.append({"source_charge": alpha, "return_charge": beta,
                                       "auxiliary_input_triple": list(triple),
                                       "pivot": pivot, "row": row})
                checks += 1
                nonzero_rows += any(row)
                max_abs_old = max(max_abs_old, abs(old_times8))
    assert checks == 32 * 165 * 32 == 168960
    assert len(rank_basis) == 4 and sorted(rank_basis) == [0, 1, 2, 6]
    assert len(pivot_rows) == 4
    minor = determinant4([[item["row"][q] for q in (0, 1, 2, 6)]
                          for item in pivot_rows])
    assert minor != 0
    result = {
        "schema": "direct-p04-w320-a3-mixed-reverse-form3-copy0-slice-v1",
        "passed": True,
        "momentum": "e0",
        "old_spatial_A3_output": {"boson": boson, "triple": list(target)},
        "source_charge_return_charge_auxiliary_input_rows_checked": checks,
        "nonzero_rows": nonzero_rows,
        "max_abs_old_reverse_cross_times8": max_abs_old,
        "candidate_columns": "Six raw degree-one form3-copy0-to-W320 source maps followed by the degree-zero BF_old P320 return, then two degree-zero source maps followed by the spatially active first-derivative returns. This is a linear relaxation of bilinear coefficient products.",
        "exact_particular_identity_coefficients_times11": exact_coefficients_times11,
        "identity_scaling": "sum(coefficients_times11 * candidate_columns) = 11 * (8 BF_old Y_old) on every checked row",
        "candidate_and_augmented_rank_mod_prime": 4,
        "prime": 1000000007,
        "pivot_rows": pivot_rows,
        "nonzero_four_by_four_minor": minor,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DERIVATIVE_SEPARATOR, SOLUTION, LAYOUT,
                                      old_source, Path(gate.__file__), Path(__file__))},
        "scope": "Exact reverse-cross identity for all 168,960 source/return charge and form3-copy0 input rows at one representative spatial old-A3 output and p=e0. This does not impose gauge descent, other old-boson outputs, other auxiliary copies or mixed-degree full closure. The displayed identity alone is not an off-shell construction.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checks, minor)


if __name__ == "__main__":
    main()
