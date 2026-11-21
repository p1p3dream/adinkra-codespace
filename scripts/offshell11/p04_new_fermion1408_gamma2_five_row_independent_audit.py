#!/usr/bin/env python3
"""Independent five-row fixed-pair quotient span replay for W1408."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as old_y
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import COORDS, projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_gamma2_aa_span.json"
OUT = BASE / "new_fermion1408_gamma2_five_row_independent_audit.json"
OLD = [Fraction(27, 80), Fraction(51, 160), Fraction(3, 160), Fraction(-3, 16)]
NEW = [[Fraction(1), -1, 1],
       [Fraction(-1, 9), Fraction(1, 10), 0],
       [Fraction(-1, 27), 0, 0]]
INDEX = {key: i for i, key in enumerate(COORDS)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reduce(column, basis):
    out = {INDEX[key]: Fraction(value) for key, value in column.items() if value}
    for pivot in sorted(basis):
        factor = out.get(pivot, 0)
        if factor:
            for row, value in basis[pivot].items():
                updated = out.get(row, 0) - factor * value
                if updated:
                    out[row] = updated
                else:
                    out.pop(row, None)
    return out


def old_return(source):
    vector = {}
    for key, value in source.items():
        j = INDEX[key]
        for coefficient, order in zip(OLD, old_y.HOOK_ORDERS):
            for axis in range(11):
                spinor, sign = old_y.y_word("hook2", j, order, axis)[0]
                slot = axis, spinor
                vector[slot] = vector.get(slot, 0) + coefficient * value * sign
    vector = {key: value for key, value in vector.items() if value}
    return {key: sum(value * H(*key, axis, spinor).get(0, 0)
                     for (axis, spinor), value in vector.items()) for key in COORDS}


def determinant(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    result = Fraction(1)
    for col in range(len(a)):
        pivot = next(i for i in range(col, len(a)) if a[i][col])
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            result = -result
        value = a[col][col]
        result *= value
        for i in range(col + 1, len(a)):
            scale = a[i][col] / value
            for j in range(col, len(a)):
                a[i][j] -= scale * a[col][j]
    return result


def main():
    expected = json.loads(PRODUCER.read_text())
    gauge = np.zeros((605, 1024), dtype=np.int64)
    for epsilon in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, epsilon).items():
                gauge[row, epsilon * 32 + beta] = value
    basis = gauge_basis(gauge)
    assert len(basis) == 55
    rows = []
    for witness in expected["rank_witnesses"]:
        source = projected_hook_basis(*COORDS[witness["source_index"]])
        target_row = witness["target_index"]
        h = source_maps(source, {}, 0)[:3]
        targets = [old_return(source)]
        for coefficients in NEW:
            w = {key: sum(coefficients[j] * h[j].get(key, 0) for j in range(3))
                 for key in set().union(*(set(x) for x in h))}
            targets.append(return_full({key: value for key, value in w.items() if value}))
        targets.append(source)
        reduced = [reduce(target, basis) for target in targets]
        values = [part.get(target_row, 0) for part in reduced[:4]]
        values.append(-reduced[4].get(target_row, 0))
        assert [str(x) for x in values] == witness["old_U_M_V_negative_identity"]
        rows.append(values)
    value = determinant(rows)
    assert value == -56320000
    report = {
        "schema": "p04-new-fermion1408-gamma2-five-row-independent-audit-v1",
        "passed": True,
        "gauge_rank": len(basis),
        "rows": [[str(x) for x in row] for row in rows],
        "determinant": str(value),
        "producer_sha256": sha(PRODUCER),
        "scope": "Exact five-row fixed-pair quotient inconsistency for frozen old hook law and three effective strict grade-two W1408 source lines. Other source categories, changed laws, W gauge graphs and full Q closure remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
