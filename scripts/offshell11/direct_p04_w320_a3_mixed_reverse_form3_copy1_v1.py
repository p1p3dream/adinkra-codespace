#!/usr/bin/env python3
"""Exact full-charge mixed reverse identity for the second form3 copy."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_a3_mixed_reverse_form3_slice_v1 import constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import projected
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
COPY0 = BASE / "w320_a3_mixed_reverse_form3_copy0_slice_v1.json"
OUT = BASE / "w320_a3_mixed_reverse_form3_copy1_slice_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    copy0 = json.loads(COPY0.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert copy0["passed"] and solution["passed"]
    form3 = next(item for item in solution["per_irrep"] if item["irrep"] == "form3")
    coefficients = [8 * Fraction(value) for value in form3["coefficient_matrix"][1]]
    assert all(value.denominator == 1 for value in coefficients)
    coefficients = [int(value) for value in coefficients]
    assert coefficients == [-9, 0, -9, 0, 0, 0]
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
    exact_coefficients_times22 = [45, 63, 45, 0, 0, 0, 126, 0]
    checked = nonzero = max_abs_old = 0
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
                assert sum(value * column for value, column
                           in zip(exact_coefficients_times22, columns)) == 22 * old_times8
                checked += 1
                nonzero += any(columns) or bool(old_times8)
                max_abs_old = max(max_abs_old, abs(old_times8))
    assert checked == 168960
    result = {
        "schema": "direct-p04-w320-a3-mixed-reverse-form3-copy1-slice-v1",
        "passed": True,
        "momentum": "e0",
        "old_spatial_A3_output": {"boson": boson, "triple": list(target)},
        "source_charge_return_charge_auxiliary_input_rows_checked": checked,
        "nonzero_rows": nonzero,
        "max_abs_old_reverse_cross_times8": max_abs_old,
        "exact_particular_identity_coefficients_times22": exact_coefficients_times22,
        "identity_scaling": "sum(coefficients_times22 * eight candidate columns) = 22 * (8 BF_old Y_old) on every checked copy1 row",
        "combined_with_copy0_rows_checked": checked + copy0["source_charge_return_charge_auxiliary_input_rows_checked"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (COPY0, SOLUTION, LAYOUT, old_source,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "Exact reverse-only identity on all form3-copy1 source/return charge and auxiliary input rows at one representative spatial old-A3 output and p=e0. The two form3 copies are independently solved at this quotient slice. Gauge descent, other outputs and full closure are not tested.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked)


if __name__ == "__main__":
    main()
