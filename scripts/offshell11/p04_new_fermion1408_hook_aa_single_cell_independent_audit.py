#!/usr/bin/env python3
"""Independent one-cell obstruction for the displayed W1408 A-A return path."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as old_y
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_fixed_rank import COORDS, projected_hook_basis

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_hook_aa_residual.json"
SOLUTION = BASE / "all11_gauge_solution.json"
OUT = BASE / "new_fermion1408_hook_aa_single_cell_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    expected = json.loads(PRODUCER.read_text())
    solution = json.loads(SOLUTION.read_text())
    coefficients = [Fraction(x) for x in next(row for row in solution["per_irrep"]
                                                if row["irrep"] == "hook2")["coefficient_matrix"][0]]
    assert coefficients == [Fraction(27, 80), Fraction(51, 160),
                            Fraction(3, 160), Fraction(-3, 16)]
    assert COORDS[0] == (0, 0, 1) and COORDS[55] == (1, 0, 1)
    source = projected_hook_basis(0, 0, 1)
    assert len(source) == 10 and source[0, 0, 1] == -27 and not source.get((1, 0, 1))
    h1, h2, h3, _ = source_maps(source, {}, 0)
    new = {key: h1.get(key, 0) - h2.get(key, 0) + h3.get(key, 0)
           for key in set(h1) | set(h2) | set(h3)}
    assert not any(new.values())
    old_spinor = [Fraction(0) for _ in range(352)]
    index = {key: i for i, key in enumerate(COORDS)}
    for key, value in source.items():
        j = index[key]
        for coefficient, order in zip(coefficients, old_y.HOOK_ORDERS):
            for vector in range(11):
                spinor, sign = old_y.y_word("hook2", j, order, vector)[0]
                old_spinor[32 * vector + spinor] += coefficient * value * sign
    support = [[i // 32, i % 32, str(value)] for i, value in enumerate(old_spinor) if value]
    assert len(support) == 10
    old_target = sum(old_spinor[32 * vector + spinor] *
                     H(1, 0, 1, vector, spinor).get(0, 0)
                     for vector in range(11) for spinor in range(32))
    assert old_target == Fraction(729, 10)
    gauge_row = [H(1, 0, 1, 0, epsilon).get(beta, 0)
                 for epsilon, beta in itertools.product(range(32), repeat=2)]
    assert not any(gauge_row)
    assert expected["compact_single_coordinate_obstruction"]["old_X0Y0_target_H_1_01"] == str(old_target)
    report = {
        "schema": "p04-new-fermion1408-hook-aa-single-cell-independent-audit-v1",
        "passed": True,
        "source_H_0_01": -27,
        "source_H_1_01": 0,
        "new_W_support": 0,
        "old_return_H_1_01": str(old_target),
        "joint_gauge_H_1_01_all_1024_zero": True,
        "old_Y_spinor_support": support,
        "old_hook_Y_coefficients": [str(x) for x in coefficients],
        "producer_sha256": sha(PRODUCER),
        "scope": "Single-coordinate necessary obstruction for the displayed H1-H2+H3 W1408 path with frozen old hook Y law at p=e0 and pair00. Other source/return Clebsch combinations, changed laws, and full Q closure remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
