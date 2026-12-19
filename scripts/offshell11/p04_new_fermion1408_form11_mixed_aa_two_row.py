#!/usr/bin/env python3
"""Two exact quotient rows obstruct one-scale A-A closure of the mixed W path."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_form11_mixed_source_descent import mixed_map
from p04_new_fermion1408_hook_fixed_rank import COORDS, projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_form11_mixed_aa_two_row.json"
COEFF = [Fraction(27, 80), Fraction(51, 160),
         Fraction(3, 160), Fraction(-3, 16)]


def old_return(hook):
    vector = {}
    for key, value in hook.items():
        j = COORDS.index(key)
        for q, order in enumerate(gate.HOOK_ORDERS):
            for u in range(11):
                spin, sign = gate.y_word("hook2", j, order, u)[0]
                vector[u, spin] = vector.get((u, spin), 0) + COEFF[q] * value * sign
    return {key: value for key, value in vector.items() if value}


def old_composition(hook, coordinate):
    return sum(value * H(*coordinate, vector, spin).get(0, 0)
               for (vector, spin), value in old_return(hook).items())


def functional_one(tensor):
    return tensor.get((1, 0, 1), 0)


def functional_two(tensor):
    return tensor.get((6, 2, 6), 0) + Fraction(1, 9) * tensor.get((0, 0, 2), 0)


def main():
    prior = json.loads((BASE / "new_fermion1408_form11_mixed_source_descent.json").read_text())
    assert prior["passed"] and prior["complete_joint_KA_source_zero_inputs"] == 32768
    for epsilon in range(32):
        gauge = {}
        for key in ((1, 0, 1), (6, 2, 6), (0, 0, 2)):
            for beta, value in H(*key, 0, epsilon).items():
                gauge.setdefault(beta, {})[key] = value
        for beta in range(32):
            tensor = gauge.get(beta, {})
            assert functional_one(tensor) == 0
            assert functional_two(tensor) == 0
    sources = [projected_hook_basis(0, 0, 1),
               projected_hook_basis(0, 1, 2)]
    functionals = [functional_one, functional_two]
    coordinates = [[(1, 0, 1)], [(6, 2, 6), (0, 0, 2)]]
    rows = []
    for source, functional, used in zip(sources, functionals, coordinates):
        assert functional(source) == 0
        w, _ = mixed_map(source, {}, {}, 0)
        target = return_full(w)
        old_coordinate = {key: old_composition(source, key) for key in used}
        row = (functional(old_coordinate), functional(target))
        rows.append(row)
    assert rows == [(Fraction(729, 10), Fraction(24)),
                    (Fraction(40), Fraction(1600, 729))]
    determinant = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
    assert determinant == -800
    result = {
        "passed": True,
        "momentum": "e0",
        "charge_pair": [0, 0],
        "frozen_old_Y_hook_coefficients": [str(x) for x in COEFF],
        "functionals": [
            "lambda1(T)=H(1;0,1)",
            "lambda2(T)=H(6;2,6)+(1/9)H(0;0,2)",
        ],
        "source_projected_hook_tensors": [
            "P_hook(T_0;01)", "P_hook(T_0;12)"
        ],
        "all_1024_joint_KA_functional_values_zero": True,
        "both_identity_functional_values_zero": True,
        "old_new_rows": [[str(x) for x in row] for row in rows],
        "exact_two_by_two_determinant": str(determinant),
        "deduction": "No single scalar coefficient on the mixed W1408 path can make the frozen equal-charge hook A-A residual a translation identity modulo K_A, even with free translation normalization.",
        "scope": "Two-row obstruction for one coupled form11-X1/form165-X0/hook429 W1408 source map and fixed hook return at alpha=beta=0. Other W source/return Clebsch, changed old laws, W gauge graphs and full closure remain open.",
        "input_sha256": {
            "mixed_source_descent": hashlib.sha256((BASE / "new_fermion1408_form11_mixed_source_descent.json").read_bytes()).hexdigest(),
            "frozen_solution": hashlib.sha256((BASE / "all11_gauge_solution.json").read_bytes()).hexdigest(),
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(rows, determinant)


if __name__ == "__main__":
    main()
