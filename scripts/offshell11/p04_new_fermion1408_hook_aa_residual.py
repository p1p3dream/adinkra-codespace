#!/usr/bin/env python3
"""Three-row necessary fixed-pair A-A closure screen for one W1408 path."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_fixed_rank import (
    COORDS, projected_hook_basis, return_full, modular_rank,
)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook_aa_residual.json"
SOLUTION = BASE / "all11_gauge_solution.json"
DEN_OLD = 160
DEN_NEW = 180


def determinant3(rows):
    a, b, c = rows
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def gauge_basis(matrix):
    basis = {}
    for col in range(matrix.shape[1]):
        v = {int(row): Fraction(int(matrix[row, col]))
             for row in np.flatnonzero(matrix[:, col])}
        for pivot in sorted(basis):
            z = v.get(pivot, 0)
            if z:
                for row, value in basis[pivot].items():
                    q = v.get(row, 0) - z * value
                    if q:
                        v[row] = q
                    else:
                        v.pop(row, None)
        if v:
            pivot = min(v)
            z = v[pivot]
            v = {row: value / z for row, value in v.items()}
            for old in basis.values():
                z = old.get(pivot, 0)
                if z:
                    for row, value in v.items():
                        q = old.get(row, 0) - z * value
                        if q:
                            old[row] = q
                        else:
                            old.pop(row, None)
            basis[pivot] = v
    assert len(basis) == 55
    return basis


def reduce_mod_gauge(column, basis):
    v = {int(row): Fraction(int(column[row]))
         for row in np.flatnonzero(column)}
    for pivot in sorted(basis):
        z = v.get(pivot, 0)
        if z:
            for row, value in basis[pivot].items():
                q = v.get(row, 0) - z * value
                if q:
                    v[row] = q
                else:
                    v.pop(row, None)
    return v


def main():
    solution = json.loads(SOLUTION.read_text())
    row = next(x for x in solution["per_irrep"] if x["irrep"] == "hook2")
    coeff = [Fraction(x) for x in row["coefficient_matrix"][0]]
    assert coeff == [Fraction(27, 80), Fraction(51, 160),
                     Fraction(3, 160), Fraction(-3, 16)]
    old_x = np.zeros((605, 352), dtype=np.int64)
    gauge = np.zeros((605, 1024), dtype=np.int64)
    for input_index, (v, spin) in enumerate(itertools.product(range(11), range(32))):
        for output_index, (i, a, b) in enumerate(COORDS):
            old_x[output_index, input_index] = H(i, a, b, v, spin).get(0, 0)
    for epsilon in range(32):
        for output_index, (i, a, b) in enumerate(COORDS):
            for beta, value in H(i, a, b, 0, epsilon).items():
                gauge[output_index, epsilon * 32 + beta] = value
    basis = gauge_basis(gauge)
    candidate_rows = []
    selected = []
    compact_witness = None
    for source_col, (v, a, b) in enumerate(COORDS):
        hook = projected_hook_basis(v, a, b)
        old_v = np.zeros(352, dtype=np.int64)
        for key, value in hook.items():
            j = COORDS.index(key)
            for q, order in enumerate(gate.HOOK_ORDERS):
                integer_coeff = int(coeff[q] * DEN_OLD)
                if not integer_coeff:
                    continue
                for u in range(11):
                    target, sign = gate.y_word("hook2", j, order, u)[0]
                    old_v[32 * u + target] += integer_coeff * value * sign
        old_target = old_x @ old_v
        h1, h2, h3, _ = source_maps(hook, {})
        w = {key: h1.get(key, 0) - h2.get(key, 0) + h3.get(key, 0)
             for key in set(h1) | set(h2) | set(h3)}
        w = {key: value for key, value in w.items() if value}
        if source_col == 0:
            assert not w and hook[(0, 0, 1)] == -27
            assert len(hook) == 10 and hook.get((1, 0, 1), 0) == 0
            old_support = [(u, spin, str(Fraction(old_v[32 * u + spin], DEN_OLD)))
                           for u in range(11) for spin in range(32)
                           if old_v[32 * u + spin]]
            assert len(old_support) == 10
            value = Fraction((old_x @ old_v)[55], DEN_OLD)
            assert value == Fraction(729, 10)
            assert not gauge[55].any()
            compact_witness = {
                "source_projected_hook_terms": len(hook),
                "source_H_0_01": str(hook[0, 0, 1]),
                "source_H_1_01": "0",
                "new_W1408_support": 0,
                "old_Y0_vector_spinor_support": old_support,
                "old_X0Y0_target_H_1_01": str(value),
                "joint_KA_target_H_1_01_all_zero": True,
            }
        target = return_full(w)
        new_target = np.zeros(605, dtype=np.int64)
        source_target = np.zeros(605, dtype=np.int64)
        for output_row, key in enumerate(COORDS):
            value = Fraction(target.get(key, 0)) * DEN_NEW
            assert value.denominator == 1
            new_target[output_row] = int(value)
            source_target[output_row] = hook.get(key, 0)
        old_q = reduce_mod_gauge(old_target, basis)
        new_q = reduce_mod_gauge(new_target, basis)
        source_q = reduce_mod_gauge(source_target, basis)
        for output_row in sorted(set(old_q) | set(new_q) | set(source_q)):
            relation = (
                Fraction(old_q.get(output_row, 0), DEN_OLD),
                Fraction(new_q.get(output_row, 0), DEN_NEW),
                -source_q.get(output_row, 0),
            )
            if not any(relation):
                continue
            candidate_rows.append(((source_col, output_row), relation))
            if len(selected) == 0:
                selected.append(((source_col, output_row), relation))
            elif len(selected) == 1:
                x = selected[0][1]
                if any(x[i] * relation[j] - x[j] * relation[i]
                       for i in range(3) for j in range(i + 1, 3)):
                    selected.append(((source_col, output_row), relation))
            elif len(selected) == 2:
                if determinant3([selected[0][1], selected[1][1], relation]):
                    selected.append(((source_col, output_row), relation))
                    break
        if len(selected) == 3:
            break
    assert len(selected) == 3
    assert compact_witness is not None
    determinant = determinant3([row for _, row in selected])
    assert determinant
    result = {
        "passed": True,
        "momentum": "e0",
        "charge_pair": [0, 0],
        "old_hook_Y_coefficients": [str(x) for x in coeff],
        "old_X0Y0_denominator": DEN_OLD,
        "new_Y0U0_denominator": DEN_NEW,
        "gauge_hook_rank_exact": len(basis),
        "compact_single_coordinate_obstruction": compact_witness,
        "tested_relation": "old_X0Y0 + t new_Y0U0 = lambda identity mod K_A, with arbitrary rational t and lambda",
        "three_relation_rows": [
            {"source_ambient_hook_index": label[0],
             "target_ambient_hook_index": label[1],
             "source_hook_coord": list(COORDS[label[0]]),
             "target_hook_coord": list(COORDS[label[1]]),
             "old_new_negative_identity": [str(x) for x in row]}
            for label, row in selected
        ],
        "three_by_three_determinant": str(determinant),
        "deduction": "No scalar coefficient on this single W1408 path makes the fixed alpha=beta=0 hook A-A block equal a free-normalization translation identity modulo K_A while the archived ten-copy old Y law remains frozen.",
        "scope": "Three-row necessary obstruction only for this one W source/return path and frozen old hook Y coefficients. Other W1408 Clebsch maps, additional auxiliaries, changed old laws, and full Q closure remain open.",
        "input_sha256": {
            "solution": hashlib.sha256(SOLUTION.read_bytes()).hexdigest(),
            "fixed_rank": hashlib.sha256((BASE / "new_fermion1408_hook_fixed_rank.json").read_bytes()).hexdigest(),
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(candidate_rows), selected, determinant)


if __name__ == "__main__":
    main()
