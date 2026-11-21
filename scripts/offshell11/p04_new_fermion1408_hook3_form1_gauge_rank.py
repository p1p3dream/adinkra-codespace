#!/usr/bin/env python3
"""Exact necessary gauge rank for all hook429 Clebsch and one form165 Clebsch."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA
from p04_aux429_projector import H
from p04_new_fermion1408_hook429_probe_v2 import G, hook_return, projector
from p04_new_fermion1408_hook_third_channel_probe import third_channel
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook3_form1_gauge_rank.json"


def source_maps(hook, form, charge=0):
    raw = [defaultdict(int) for _ in range(3)]
    for (i, a, b), value in hook.items():
        if i == 0:
            raw[0][a, b, charge] += ETA[a] * ETA[b] * value
        spin, sign = product(G[i], G[0])[charge]
        raw[1][a, b, spin] += ETA[a] * ETA[b] * ETA[i] * value * sign
    for (i, a, b), value in form.items():
        if i == 0:
            raw[2][a, b, charge] += ETA[a] * ETA[b] * value
    return [projector({k: v for k, v in r.items() if v}) for r in raw[:2]] + [
        third_channel(hook, charge),
        projector({k: v for k, v in raw[2].items() if v}),
    ]


def determinant(matrix):
    n = len(matrix)
    return sum((-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n)) *
               __import__("math").prod(matrix[i][p[i]] for i in range(n))
               for p in itertools.permutations(range(n)))


def rank_witness(rows, width):
    reduced = {}
    witnesses = []
    for label, row in rows:
        x = [Fraction(a) for a in row]
        for j, pivot in sorted(reduced.items()):
            if x[j]:
                scale = x[j]
                x = [a - scale * b for a, b in zip(x, pivot)]
        if any(x):
            j = next(k for k, a in enumerate(x) if a)
            x = [a / x[j] for a in x]
            reduced[j] = x
            witnesses.append((label, row))
            if len(witnesses) == width:
                break
    return witnesses


def main():
    # Three hook maps are independent on the exact projected hook source.
    hook_rows = []
    for source_vector, coordinate in ((0, (4, 6, 29)),
                                      (0, (0, 4, 8)),
                                      (1, (0, 4, 8))):
        hook = {}
        for i in range(11):
            for a, b in itertools.combinations(range(11), 2):
                value = H(i, a, b, source_vector, 0).get(0, 0)
                if value:
                    hook[i, a, b] = value
        maps = source_maps(hook, {})[:3]
        hook_rows.append([m.get(coordinate, 0) for m in maps])
    hook_minor = determinant(hook_rows)
    assert hook_minor == Fraction(920, 243)
    all_rows = []
    for epsilon in range(32):
        for beta in range(32):
            hook, form = gauge_sources(epsilon, beta)
            maps = source_maps(hook, form)
            for a, b in itertools.combinations(range(1, 11), 2):
                row = tuple(hook_return(w, 0, 0, a, b) for w in maps)
                if any(row):
                    all_rows.append(((epsilon, beta, a, b), row))
    kernel = [Fraction(1), Fraction(-1), Fraction(1), Fraction(0)]
    assert all(sum(a * b for a, b in zip(kernel, row)) == 0 for _, row in all_rows)
    witness = rank_witness(all_rows, 3)
    matrix = [list(row) for _, row in witness]
    det = determinant([[row[j] for j in (0, 1, 3)] for row in matrix])
    assert len(witness) == 3 and det
    mutation = [[row[j] for j in (0, 1, 3)] for row in matrix]
    mutation[0][0] += 1
    physical_hook = {(0, 1, 2): 2, (1, 0, 2): 1, (2, 0, 1): -1}
    physical = [hook_return(w, 0, 0, 1, 2)
                for w in source_maps(physical_hook, {})]
    assert sum(a * b for a, b in zip(kernel, physical)) == 0
    hook_witness = {}
    for i in range(11):
        for a, b in itertools.combinations(range(11), 2):
            value = H(i, a, b, 1, 0).get(0, 0)
            if value:
                hook_witness[i, a, b] = value
    witness_maps = source_maps(hook_witness, {})
    w = {key: witness_maps[0].get(key, 0) - witness_maps[1].get(key, 0)
         + witness_maps[2].get(key, 0)
         for key in set().union(*(set(m) for m in witness_maps[:3]))}
    w = {key: value for key, value in w.items() if value}
    assert len(w) == 18 and w[0, 4, 8] == Fraction(-10, 3)
    quotient_value = hook_return(w, 0, 0, 1, 10)
    assert quotient_value == -800
    result = {
        "passed": True,
        "momentum": "e0",
        "charges": [0, 0],
        "source_channels": ["hook H1", "hook H2", "hook H3", "form165-X0 F1"],
        "hook3_independence_minor": str(hook_minor),
        "hook3_Hom_dimension": 3,
        "gauge_separator_rows_examined": 32 * 32 * 45,
        "nonzero_rows": len(all_rows),
        "rank": len(witness),
        "gauge_kernel": [str(x) for x in kernel],
        "all_45_separator_gauge_rows_annihilated_by_kernel": True,
        "pure_hook_lambda12_four_channel_values": [str(x) for x in physical],
        "pure_hook_kernel_lambda12": "0",
        "kernel_nongauge_source": "hook429 tensor H(i,a,b,v=1,s=0) restricted to coefficient beta=0",
        "kernel_W1408_support": len(w),
        "kernel_W1408_coordinate_0_4_spin8": str(w[0, 4, 8]),
        "kernel_return_lambda_1_10": str(quotient_value),
        "lambda_1_10_annihilates_joint_KA": True,
        "exact_four_row_witness": [
            {"gauge_spinor": label[0], "X_charge": label[1],
             "separator_axes": list(label[2:]), "values": [str(x) for x in row]}
            for label, row in witness
        ],
        "determinant_columns_H1_H2_F1": str(det),
        "first_entry_mutation_changes_determinant": determinant(mutation) != det,
        "deduction": "The four-channel necessary gauge screen has rank three and unique kernel H1-H2+H3. It kills the selected pure-hook lambda12 output but has a distinct exact nonzero quotient lambda_1_10 matrix element. Full A/K_A descent remains untested.",
        "scope": "Necessary 45-separator gauge screen for a four-channel subset, not the complete 20D source or 6D return Hom space, and not full A/K_A descent.",
        "input_sha256": {
            "third_channel_probe": hashlib.sha256((BASE / "new_fermion1408_hook_third_channel_probe.json").read_bytes()).hexdigest(),
            "three_source_holdout": hashlib.sha256((BASE / "new_fermion1408_three_source_holdout.json").read_bytes()).hexdigest(),
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(all_rows), len(witness), det)


if __name__ == "__main__":
    main()
