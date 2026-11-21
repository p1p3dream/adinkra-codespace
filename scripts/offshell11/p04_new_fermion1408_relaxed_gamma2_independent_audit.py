#!/usr/bin/env python3
"""Independent exact row-span audit of the relaxed gamma2 hook gauge screen."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from p04_aux429_projector import H
from p04_new_fermion1408_form11_mixed_source_descent import gauge_vector_x1, raw_vector
from p04_new_fermion1408_gamma2_aa_span import COORDS, NEW_COEFF, OLD_COEFF, old_target
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis, return_full
from p04_new_fermion1408_hook429_probe_v2 import projector
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
GAUGE = BASE / "new_fermion1408_gamma2_composite_gauge.json"
AA = BASE / "new_fermion1408_gamma2_relaxed_aa.json"
OUT = BASE / "new_fermion1408_relaxed_gamma2_independent_audit.json"
COORD_INDEX = {key: i for i, key in enumerate(COORDS)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quotient(values, pivots):
    out = {COORD_INDEX[key]: Fraction(value) for key, value in values.items() if value}
    for pivot in sorted(pivots):
        scalar = out.get(pivot, 0)
        if scalar:
            for row, coefficient in pivots[pivot].items():
                new = out.get(row, 0) - scalar * coefficient
                if new:
                    out[row] = new
                else:
                    out.pop(row, None)
    return out


def determinant(matrix):
    work = [[Fraction(value) for value in row] for row in matrix]
    det = Fraction(1)
    for col in range(len(work)):
        pivot = next((i for i in range(col, len(work)) if work[i][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            work[col], work[pivot] = work[pivot], work[col]
            det = -det
        d = work[col][col]
        det *= d
        for i in range(col + 1, len(work)):
            z = work[i][col] / d
            for j in range(col, len(work)):
                work[i][j] -= z * work[col][j]
    return det


def main() -> None:
    prior_g = json.loads(GAUGE.read_text())
    prior_a = json.loads(AA.read_text())
    assert prior_g["passed"] and prior_a["passed"]
    gauge = np.zeros((len(COORDS), 1024), dtype=np.int64)
    old_x = np.zeros((len(COORDS), 352), dtype=np.int64)
    for epsilon in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, epsilon).items():
                gauge[row, epsilon * 32 + beta] = value
    for field in range(352):
        v, spin = divmod(field, 32)
        for row, key in enumerate(COORDS):
            old_x[row, field] = H(*key, v, spin).get(0, 0)
    pivots = gauge_basis(gauge)
    assert len(pivots) == 55

    # A two-row 2x2 pivot fixes all seven-channel gauge responses if rank two.
    witness_rows = [tuple(Fraction(value) for value in x["seven_channel_response"])
                    for x in prior_g["two_quotient_response_witnesses"]]
    minor = determinant([[row[0], row[1]] for row in witness_rows])
    assert str(minor) == prior_g["minor_H1_H2"] and minor != 0
    gauge_rows = 0
    for epsilon in range(32):
        for beta in range(32):
            hook, form = gauge_sources(epsilon, beta)
            h1, h2, h3, _ = source_maps(hook, {}, 0)
            f1, f2, f3, _ = source_maps(form, {}, 0)
            vector = gauge_vector_x1(epsilon, beta)
            v = projector(raw_vector(vector, 0, 0))
            reduced = [quotient(return_full(w), pivots)
                       for w in (h1, h2, h3, f1, f2, f3, v)]
            for key in set().union(*(set(x) for x in reduced)):
                row = [x.get(key, Fraction(0)) for x in reduced]
                a = (row[0] * witness_rows[1][1] - row[1] * witness_rows[1][0]) / minor
                b = (witness_rows[0][0] * row[1] - witness_rows[0][1] * row[0]) / minor
                assert all(row[j] == a * witness_rows[0][j] + b * witness_rows[1][j]
                           for j in range(7)), (epsilon, beta, key)
                gauge_rows += 1
    assert gauge_rows > 2

    # The five saved rows are an exact rank-five witness. All pure-hook rows
    # must satisfy the one-dimensional relation, so rank cannot exceed five.
    w = [tuple(Fraction(x) for x in row["old_U_M_V_E_negative_identity"])
         for row in prior_a["rank_witnesses"]]
    five_minor = determinant([[row[j] for j in (0, 1, 2, 3, 5)] for row in w])
    assert five_minor != 0
    relation = tuple(Fraction(x) for x in
                     prior_a["unique_relation_kernel_old_U_M_V_E_negative_identity"])
    assert relation[0] == 0
    assert all(sum(row[j] * relation[j] for j in range(6)) == 0 for row in w)
    e = (Fraction(-8, 7), Fraction(36, 35), Fraction(0))
    pure_rows = 0
    for triple in COORDS:
        hook = projected_hook_basis(*triple)
        h = source_maps(hook, {})[:3]
        targets = [old_target(hook, old_x)]
        for coefficients in list(NEW_COEFF) + [e]:
            w_source = {key: sum(coefficients[j] * h[j].get(key, 0)
                                 for j in range(3))
                        for key in set().union(*(set(x) for x in h))}
            targets.append(return_full({key: value for key, value in w_source.items() if value}))
        targets.append(hook)
        reduced = [quotient(target, pivots) for target in targets]
        for key in set().union(*(set(x) for x in reduced)):
            row = [x.get(key, Fraction(0)) for x in reduced[:5]] + [-reduced[5].get(key, 0)]
            if any(row):
                assert sum(row[j] * relation[j] for j in range(6)) == 0, (triple, key)
                pure_rows += 1
    assert pure_rows == prior_a["quotient_rows_scanned"]
    receipt = {
        "schema": "p04-new-fermion1408-relaxed-gamma2-independent-audit-v1",
        "passed": True,
        "joint_gauge_generators": 1024,
        "hook_gauge_rank": 55,
        "gauge_quotient_response_rows_checked": gauge_rows,
        "gauge_response_rank": 2,
        "gauge_minor": str(minor),
        "pure_hook_sources": len(COORDS),
        "pure_hook_quotient_rows_checked": pure_rows,
        "pure_hook_response_rank": 5,
        "pure_hook_five_minor": str(five_minor),
        "unique_relation": [str(value) for value in relation],
        "old_frozen_coefficient_in_relation": str(relation[0]),
        "scope": "Fixed pair00, e0, complete strict gamma2 source seven-channel screen under the unique constant hook return and necessary return-gauge compatibility. The frozen old hook column is not in the relaxed new-path-plus-identity span. This is not a full auxiliary gauge graph or all-charge off-shell obstruction.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (GAUGE, AA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
