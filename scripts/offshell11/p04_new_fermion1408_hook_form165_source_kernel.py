#!/usr/bin/env python3
"""Exact low-dimensional gauge kernel for hook429 and both form165 copies."""
from __future__ import annotations

import hashlib
import itertools
import json
import os
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis
from p04_new_fermion1408_hook429_probe_v2 import C, G
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook_form165_source_kernel.json"
NAMES = [
    "hook429_H1", "hook429_H2", "hook429_H3",
    "form165_X0_F1", "form165_X0_F2", "form165_X0_F3",
    "form165_X1_F1", "form165_X1_F2", "form165_X1_F3",
]


def form_x1_source(epsilon, beta):
    out = {}
    for triple in itertools.combinations(range(1, 11), 3):
        target, sign = product(C, word(G, (0,) + triple))[epsilon]
        if target != beta:
            continue
        for i in triple:
            a, b = tuple(x for x in triple if x != i)
            sequence = (i, a, b)
            orientation = (-1) ** sum(sequence[j] > sequence[k]
                                      for j in range(3) for k in range(j + 1, 3))
            out[i, a, b] = sign * orientation
    return out


def row_basis_add(basis, row):
    v = [Fraction(x) for x in row]
    for pivot in sorted(basis):
        z = v[pivot]
        if z:
            v = [a - z * b for a, b in zip(v, basis[pivot])]
    if not any(v):
        return False
    pivot = next(i for i, x in enumerate(v) if x)
    z = v[pivot]
    v = [x / z for x in v]
    for old in basis.values():
        z = old[pivot]
        if z:
            old[:] = [a - z * b for a, b in zip(old, v)]
    basis[pivot] = v
    return True


def nullspace(basis):
    free = [i for i in range(9) if i not in basis]
    result = []
    for column in free:
        x = [Fraction(0) for _ in range(9)]
        x[column] = 1
        for pivot, row in basis.items():
            x[pivot] = -row[column]
        result.append(x)
    return result


def main():
    basis = {}
    witnesses = []
    inputs = 0
    rows_examined = 0
    max_charge = int(os.environ.get("P04_MAX_NEW_CHARGE", "32"))
    for charge in range(max_charge):
        for epsilon in range(32):
            for beta in range(32):
                hook, form0 = gauge_sources(epsilon, beta)
                form1 = form_x1_source(epsilon, beta)
                maps = (source_maps(hook, {}, charge)[:3]
                        + source_maps(form0, {}, charge)[:3]
                        + source_maps(form1, {}, charge)[:3])
                assert len(maps) == 9
                inputs += 1
                for key in set().union(*(set(m) for m in maps)):
                    row = tuple(m.get(key, 0) for m in maps)
                    if row_basis_add(basis, row):
                        witnesses.append({
                            "new_charge": charge, "gauge_spinor": epsilon,
                            "X_charge": beta, "W_coordinate": list(key),
                            "values": [str(x) for x in row],
                        })
                    rows_examined += 1
                if len(basis) == 6:
                    break
            if len(basis) == 6:
                break
        if len(basis) == 6:
            break
    kernel = nullspace(basis)
    assert [Fraction(1), Fraction(-1), Fraction(1)] == kernel[0][:3]
    assert inputs == 32 * 32 * 32 and len(basis) == 5 and len(kernel) == 4
    expected = [
        [Fraction(1), Fraction(-1), Fraction(1), 0, 0, 0, 0, 0, 0],
        [Fraction(0), Fraction(0), Fraction(0), 1, -1, 1, 0, 0, 0],
        [Fraction(0), Fraction(0), Fraction(0), 0, 0, 0, 1, 0, 0],
        [Fraction(-1, 9), Fraction(1, 10), 0,
         Fraction(-7, 9), 1, 0, 0, 0, 0],
    ]
    assert all(not any(sum(x[j] * row[j] for j in range(9))
                       for row in basis.values()) for x in expected)
    hook_obstruction_source = projected_hook_basis(0, 0, 1)
    hook_maps = source_maps(hook_obstruction_source, {})[:3]
    assert all(not any(sum(x[j] * hook_maps[j].get(key, 0)
                           for j in range(3))
                       for key in set().union(*(set(m) for m in hook_maps)))
               for x in expected)
    result = {
        "passed": True,
        "source_channels": NAMES,
        "max_new_charge": max_charge,
        "all_new_charge_gauge_inputs": inputs,
        "all_W_coordinate_rows": rows_examined,
        "exact_response_rank": len(basis),
        "exact_gauge_kernel": [[str(x) for x in v] for v in kernel],
        "four_structural_kernel_generators": [[str(x) for x in v] for v in expected],
        "all_four_kernel_generators_kill_AA_obstruction_source": True,
        "independent_row_witnesses": witnesses,
        "scope": "Complete all-charge p=e0 strict source-annihilation kernel in the nine-channel hook429+form165-X0+form165-X1 subfamily. Other eleven A-to-W1408 source Hom channels, nonzero W gauge graphs, changed old laws and full Q closure remain open.",
        "input_sha256": {
            "hook_source_descent": hashlib.sha256((BASE / "new_fermion1408_hook3_source_descent.json").read_bytes()).hexdigest(),
            "F4_curvature": hashlib.sha256((BASE / "new_fermion1408_threeform_curvature.json").read_bytes()).hexdigest(),
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(basis), inputs, rows_examined, result["exact_gauge_kernel"])


if __name__ == "__main__":
    main()
