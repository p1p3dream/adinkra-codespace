#!/usr/bin/env python3
"""Exact three-row separator for constant form3-to-W320 and linear return."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import projected
from p04_aux165_variance_canary import (A_DUAL, F_DUAL, form_action,
                                        spin_action, vector_action)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_a3_derivative_return_separator_v1.json"
BASIS = BASE / "w320_a3_return_degree1_explicit_basis_v1.json"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(triple, charge):
    # Form coordinates are dual, while W vector coordinates are primal.
    metric = 1
    for axis in triple:
        metric *= gate.ETA[axis]
    raw = [0] * 352
    for position, u in enumerate(triple):
        remainder = tuple(axis for axis in triple if axis != u)
        spin, sign = gate.word(gate.G, remainder)[charge]
        raw[32 * u + spin] += metric * (-1 if position % 2 else 1) * sign
    return raw


def check_source_covariance():
    assert A_DUAL and not F_DUAL
    checked = 0
    for a, b in itertools.combinations(range(11), 2):
        for triple in ((0, 1, 2), (3, 4, 5), (3, 6, 7)):
            for charge in (0, 1, 7):
                raw = source(triple, charge)
                lhs = [0] * 352
                for u in range(11):
                    for spin in range(32):
                        value = raw[32 * u + spin]
                        if not value:
                            continue
                        for target, factor in vector_action(a, b, u, F_DUAL):
                            lhs[32 * target + spin] += factor * value
                        target, factor = spin_action(gate.G, a, b, spin)
                        lhs[32 * u + target] += factor * value
                target, factor = spin_action(gate.G, a, b, charge)
                rhs = [factor * value for value in source(triple, target)]
                for new_triple, coefficient in form_action(a, b, triple).items():
                    next_source = source(new_triple, charge)
                    rhs = [value + coefficient * next_value
                           for value, next_value in zip(rhs, next_source)]
                assert lhs == rhs, (a, b, triple, charge)
                checked += 1
    assert checked == 495
    return checked


def main():
    assert not OUT.exists()
    basis = json.loads(BASIS.read_text())
    inventory = json.loads(INVENTORY.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert basis["passed"] and inventory["passed"] and solution["passed"]
    assert basis["two_by_two_determinant"] == -77
    assert inventory["Hom_rows"]["form165"]["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    covariance_checks = check_source_covariance()
    target_triple = (3, 4, 5)
    target_charge = source_charge = 0
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    boson = 66 + list(itertools.combinations(range(11), 3)).index(target_triple)
    assert boson == 175
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw,
              offset + 4 * ((target_charge * 231 + boson) * 352 + index))[0]
              for index in range(352)]
    form3 = next(item for item in solution["per_irrep"] if item["irrep"] == "form3")
    coefficients = [Fraction(value) for value in form3["coefficient_matrix"][0]]
    rows = []
    for triple in ((0, 1, 2), (3, 4, 5), (3, 6, 7)):
        raw = source(triple, source_charge)
        projected_source = projected(raw)
        returns = response(projected_source, target_triple, target_charge)
        j = gate.INDEX["form3"].index(triple)
        old = Fraction(0)
        for q, order in enumerate(gate.FORM_ORDERS):
            if coefficients[q]:
                for u in range(11):
                    spin, sign = gate.y_word("form3", j, order, u)[source_charge]
                    old += coefficients[q] * sign * bf[32 * u + spin]
        rows.append({"auxiliary_input_triple": list(triple),
                     "eleven_times_return_basis": returns,
                     "old_BF_Y": str(old),
                     "constant_source_nonzero": [[i, v] for i, v in enumerate(raw) if v]})
    assert [item["eleven_times_return_basis"] for item in rows] == [
        [-9, 8], [-24, 3], [-2, 3]]
    assert [item["old_BF_Y"] for item in rows] == ["-9/2", "-54", "0"]
    separator = [-6, 1, 15]
    assert all(sum(separator[i] * rows[i]["eleven_times_return_basis"][j]
                   for i in range(3)) == 0 for j in range(2))
    residual = sum(separator[i] * Fraction(rows[i]["old_BF_Y"])
                   for i in range(3))
    assert residual == -27
    minor = (-24) * 3 - 3 * (-2)
    assert minor == -66
    result = {
        "schema": "direct-p04-w320-a3-derivative-return-separator-v1",
        "passed": True,
        "momentum": "e0",
        "charge_pair": [source_charge, target_charge],
        "old_spatial_A3_output": {"boson": boson, "triple": list(target_triple)},
        "source_covariance_checks": covariance_checks,
        "form3_copy0_constant_source_Hom_dimension": 1,
        "spatially_active_first_derivative_return_Hom_dimension": 2,
        "rows": rows,
        "exact_two_column_minor": minor,
        "exact_separator": separator,
        "separator_on_both_return_columns": [0, 0],
        "separator_on_archived_old_reverse_cross": str(residual),
        "consequence": "The three-row exact separator excludes cancellation of these archived form3-copy0 to spatial old-A3 reverse-cross cells by any constant form3-to-W320 source followed by any first-derivative Lorentz-equivariant W320-to-old-A3 return. The pure p-wedge return is zero on this spatial target. The temporal first source row is necessary in the fixed old auxiliary/gauge presentation.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (BASIS, INVENTORY, SOLUTION, LAYOUT,
                                      old_source, Path(gate.__file__), Path(__file__))},
        "scope": "Fixed archived old and auxiliary arrows and gauge presentation, same total derivative degree, one W320 or any number of independent W320 copies with constant form3 source and linear return. Does not exclude higher derivatives, derivative sources paired with altered return degree, added other fermion irreps, modified old arrows or full off-shell constructions.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), residual)


if __name__ == "__main__":
    main()
