#!/usr/bin/env python3
"""Exact frozen-hook A-A span of all three effective gamma2 W1408 paths."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_fixed_rank import COORDS, projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_gamma2_aa_span.json"
OLD_COEFF = [Fraction(27, 80), Fraction(51, 160),
             Fraction(3, 160), Fraction(-3, 16)]
NEW_COEFF = [
    [Fraction(1), Fraction(-1), Fraction(1)],      # U_hook
    [Fraction(-1, 9), Fraction(1, 10), Fraction(0)], # M
    [Fraction(-1, 27), Fraction(0), Fraction(0)],   # V
]
COORD_INDEX = {key: row for row, key in enumerate(COORDS)}


def reduce_mod_gauge(values, basis):
    out = {COORD_INDEX[key]: Fraction(value) for key, value in values.items() if value}
    for pivot in sorted(basis):
        z = out.get(pivot, 0)
        if z:
            for row, value in basis[pivot].items():
                v = out.get(row, 0) - z * value
                if v:
                    out[row] = v
                else:
                    out.pop(row, None)
    return out


def add_row(basis, row):
    v = [Fraction(x) for x in row]
    for pivot in sorted(basis):
        z = v[pivot]
        if z:
            v = [x - z * y for x, y in zip(v, basis[pivot])]
    if not any(v):
        return False
    pivot = next(i for i, x in enumerate(v) if x)
    z = v[pivot]
    v = [x / z for x in v]
    for old in basis.values():
        z = old[pivot]
        if z:
            old[:] = [x - z * y for x, y in zip(old, v)]
    basis[pivot] = v
    return True


def determinant(rows):
    a = [[Fraction(x) for x in row] for row in rows]
    n = len(a)
    det = Fraction(1)
    for col in range(n):
        pivot = next((row for row in range(col, n) if a[row][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            det = -det
        value = a[col][col]
        det *= value
        for row in range(col + 1, n):
            scale = a[row][col] / value
            for j in range(col, n):
                a[row][j] -= scale * a[col][j]
    return det


def old_target(hook, old_x):
    vector = np.zeros(352, dtype=np.int64)
    for key, value in hook.items():
        j = COORD_INDEX[key]
        for q, order in enumerate(gate.HOOK_ORDERS):
            c = int(OLD_COEFF[q] * 160)
            for u in range(11):
                spin, sign = gate.y_word("hook2", j, order, u)[0]
                vector[32 * u + spin] += c * value * sign
    target = old_x @ vector
    return {key: Fraction(int(target[row]), 160)
            for row, key in enumerate(COORDS) if target[row]}


def main():
    sources = [
        BASE / "new_fermion1408_hook_form165_source_kernel.json",
        BASE / "new_fermion1408_form11_mixed_source_descent.json",
        BASE / "new_fermion1408_form11_mixed_aa_two_row.json",
    ]
    assert all(json.loads(path.read_text())["passed"] for path in sources)
    gauge = np.zeros((605, 1024), dtype=np.int64)
    old_x = np.zeros((605, 352), dtype=np.int64)
    for epsilon in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, epsilon).items():
                gauge[row, epsilon * 32 + beta] = value
    for field in range(352):
        v, spin = divmod(field, 32)
        for row, key in enumerate(COORDS):
            old_x[row, field] = H(*key, v, spin).get(0, 0)
    gauge_pivots = gauge_basis(gauge)
    assert len(gauge_pivots) == 55
    response = {}
    witnesses = []
    scanned = 0
    for source_col, triple in enumerate(COORDS):
        hook = projected_hook_basis(*triple)
        h1, h2, h3, _ = source_maps(hook, {})
        maps = [h1, h2, h3]
        targets = [old_target(hook, old_x)]
        for coefficients in NEW_COEFF:
            w = {key: sum(coefficients[j] * maps[j].get(key, 0)
                          for j in range(3))
                 for key in set(h1) | set(h2) | set(h3)}
            w = {key: value for key, value in w.items() if value}
            targets.append(return_full(w))
        targets.append(hook)
        reduced = [reduce_mod_gauge(target, gauge_pivots) for target in targets]
        for target_row in sorted(set().union(*(set(x) for x in reduced))):
            row = tuple(x.get(target_row, 0) for x in reduced[:4]) + (
                -reduced[4].get(target_row, 0),)
            if any(row):
                scanned += 1
                if add_row(response, row):
                    witnesses.append({
                        "source_index": source_col, "source_hook_coord": list(triple),
                        "target_index": target_row,
                        "target_hook_coord": list(COORDS[target_row]),
                        "old_U_M_V_negative_identity": [str(x) for x in row],
                    })
        if len(response) == 5:
            break
    result = {
        "passed": True,
        "momentum": "e0",
        "charge_pair": [0, 0],
        "gauge_hook_rank": len(gauge_pivots),
        "new_source_kernel_lines": ["U_hook", "M_hook_form165X0", "V_hook_form165X0_form11X1"],
        "frozen_old_Y_coefficients": [str(x) for x in OLD_COEFF],
        "quotient_rows_scanned": scanned,
        "exact_relation_rank": len(response),
        "rank_witnesses": witnesses,
        "rank_witness_determinant": str(determinant([
            witness["old_U_M_V_negative_identity"] for witness in witnesses])),
        "scope": "Linear fixed-pair A-A closure screen on the complete pure-hook input summand for the three effective strict gamma2 source-kernel lines and unique constant W1408-to-hook429 return. Other source categories and changed old laws remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in sources},
    }
    assert len(witnesses) == 5
    assert determinant([w["old_U_M_V_negative_identity"] for w in witnesses]) != 0
    mutated = [list(w["old_U_M_V_negative_identity"]) for w in witnesses]
    mutated[0][0] = str(Fraction(mutated[0][0]) + 1)
    result["mutation_control"] = {
        "mutation": "first_old_witness_coefficient_plus_one",
        "mutated_determinant": str(determinant(mutated)),
        "detected": determinant(mutated) != determinant([
            w["old_U_M_V_negative_identity"] for w in witnesses]),
    }
    assert result["mutation_control"]["detected"]
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(response), scanned, witnesses)


if __name__ == "__main__":
    main()
