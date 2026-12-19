#!/usr/bin/env python3
"""Independent exact two-functional check of the mixed W1408 path."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as old_y
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_fixed_rank import COORDS, projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_form11_mixed_aa_two_row.json"
OUT = BASE / "new_fermion1408_form11_mixed_aa_two_row_independent_audit.json"
COEFF = [Fraction(27, 80), Fraction(51, 160), Fraction(3, 160), Fraction(-3, 16)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def old_return(source, target):
    value = Fraction(0)
    for hook_coord, factor in source.items():
        j = COORDS.index(hook_coord)
        for coefficient, order in zip(COEFF, old_y.HOOK_ORDERS):
            for vector in range(11):
                spinor, sign = old_y.y_word("hook2", j, order, vector)[0]
                value += factor * coefficient * sign * H(*target, vector, spinor).get(0, 0)
    return value


def functional(tensor, number):
    if number == 0:
        return tensor.get((1, 0, 1), 0)
    return tensor.get((6, 2, 6), 0) + Fraction(tensor.get((0, 0, 2), 0), 9)


def main():
    expected = json.loads(PRODUCER.read_text())
    targets = [[(1, 0, 1)], [(6, 2, 6), (0, 0, 2)]]
    sources = [projected_hook_basis(0, 0, 1), projected_hook_basis(0, 1, 2)]
    rows = []
    for i, (source, used) in enumerate(zip(sources, targets)):
        assert functional(source, i) == 0
        h1 = source_maps(source, {}, 0)[0]
        w = {key: -Fraction(value, 27) for key, value in h1.items() if value}
        new_target = return_full(w)
        old_target = {key: old_return(source, key) for key in used}
        rows.append([functional(old_target, i), functional(new_target, i)])
    assert rows == [[Fraction(729, 10), Fraction(24)],
                    [Fraction(40), Fraction(1600, 729)]]
    gauge_checks = 0
    for epsilon in range(32):
        for beta in range(32):
            tensor = {key: H(*key, 0, epsilon).get(beta, 0)
                      for used in targets for key in used}
            assert functional(tensor, 0) == functional(tensor, 1) == 0
            gauge_checks += 1
    determinant = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
    assert determinant == -800
    report = {
        "schema": "p04-new-fermion1408-mixed-aa-two-row-independent-audit-v1",
        "passed": True,
        "old_new_rows": [[str(x) for x in row] for row in rows],
        "determinant": str(determinant),
        "joint_gauge_inputs_checked": gauge_checks,
        "source_identity_functionals_zero": True,
        "producer_sha256": sha(PRODUCER),
        "scope": "No one-scale closure of the displayed mixed W1408 path under frozen hook Y law at pair00. Other source/return maps, changed laws and full Q closure remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
