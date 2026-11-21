#!/usr/bin/env python3
"""Full pure-hook fixed-pair A-A span under two explicit hook gauge extensions."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_new_fermion1408_gamma2_aa_span as aa
import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_fixed_rank import COORDS, projected_hook_basis, return_full
from p04_hook_gauge_extension_rank import INDEX, insert, new54_columns, new320_columns

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/hook_gauge_extension_span.json"


def gauge_basis():
    basis = {}
    for eps in range(32):
        for beta in range(32):
            insert(basis, {key: H(*key, 0, eps).get(beta, 0) for key in COORDS})
    assert len(basis) == 55
    return basis


def old_x_matrix():
    out = np.zeros((605, 352), dtype=np.int64)
    for field in range(352):
        v, spin = divmod(field, 32)
        for row, key in enumerate(COORDS):
            out[row, field] = H(*key, v, spin).get(0, 0)
    return out


def test(name, basis, old_x):
    rows = {}
    witnesses = []
    all_rows = []
    scanned = 0
    for source_col, triple in enumerate(COORDS):
        hook = projected_hook_basis(*triple)
        h1, h2, h3, _ = source_maps(hook, {})
        maps = [h1, h2, h3]
        targets = [aa.old_target(hook, old_x)]
        for coefficients in aa.NEW_COEFF:
            w = {key: sum(coefficients[j] * maps[j].get(key, 0) for j in range(3))
                 for key in set(h1) | set(h2) | set(h3)}
            targets.append(return_full({key: z for key, z in w.items() if z}))
        targets.append(hook)
        reduced = [aa.reduce_mod_gauge(target, basis) for target in targets]
        for target_row in sorted(set().union(*(set(x) for x in reduced))):
            row = tuple(x.get(target_row, 0) for x in reduced[:4]) + (
                -reduced[4].get(target_row, 0),)
            if any(row):
                scanned += 1
                all_rows.append(row)
                if aa.add_row(rows, row):
                    witnesses.append([source_col, target_row, [str(z) for z in row]])
    free = [j for j in range(5) if j not in rows]
    kernel = []
    for j in free:
        vector = [Fraction(0)] * 5
        vector[j] = 1
        for pivot, row in rows.items():
            vector[pivot] = -row[j]
        kernel.append(vector)
    residual_checks = 0
    for row in all_rows:
        for vector in kernel:
            assert sum(a * b for a, b in zip(row, vector)) == 0
            residual_checks += 1
    # A one-cell mutation of a complete source-target equation must break a
    # nonzero-old-coefficient relation rather than merely alter a digest.
    mutated = list(next(row for row in all_rows if row[0]))
    mutated[0] += 1
    mutation_detected = any(sum(a * b for a, b in zip(mutated, vector)) != 0
                            for vector in kernel if vector[0])
    assert mutation_detected
    endpoint_pairs = [(v[0], v[4]) for v in kernel]
    if len(endpoint_pairs) == 1:
        fixed_endpoints = endpoint_pairs[0][0] == endpoint_pairs[0][1] != 0
    else:
        fixed_endpoints = any(a * d - b * c != 0
                              for i, (a, b) in enumerate(endpoint_pairs)
                              for c, d in endpoint_pairs[i + 1:])
    # The row-space RREF records every scanned row, so the kernel is global.
    assert len(rows) == len(witnesses)
    return {
        "gauge_rank": len(basis), "response_rank": len(rows),
        "scanned_nonzero_rows": scanned,
        "witnesses": witnesses,
        "kernel": [[str(z) for z in v] for v in kernel],
        "some_relation_has_nonzero_old_column": any(v[0] for v in kernel),
        "fixed_old_coefficient_one_and_negative_identity_one_compatible": fixed_endpoints,
        "endpoint_pairs_for_kernel_basis": [[str(a), str(b)] for a, b in endpoint_pairs],
        "exact_all_row_relation_checks": residual_checks,
        "one_cell_old_mutation_detected": mutation_detected,
    }


def old_fermion_gauge_witness(hook):
    out = [0] * 352
    for key, value in hook.items():
        j = INDEX[key]
        for q, order in enumerate(gate.HOOK_ORDERS):
            c = int(aa.OLD_COEFF[q] * 160)
            for u in range(11):
                spin, sign = gate.y_word("hook2", j, order, u)[0]
                out[32 * u + spin] += c * value * sign
    transverse = [[j, z] for j, z in enumerate(out) if j >= 32 and z]
    assert transverse
    return {
        "charge": 0, "coefficient_denominator": 160,
        "transverse_nonzero_count": len(transverse),
        "first_transverse_cells": transverse[:12],
        "conclusion": "Not in unchanged old gravitino gauge K_psi(e0)=e0 tensor S32; a direct gauge extension requires additional fermion gauge or altered Y.",
    }


def main():
    old = gauge_basis()
    old_x = old_x_matrix()
    b54 = {k: dict(v) for k, v in old.items()}
    for col in new54_columns():
        insert(b54, col)
    b320 = {k: dict(v) for k, v in old.items()}
    for col in new320_columns():
        insert(b320, col)
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "columns": ["frozen_old", "U", "M", "V", "negative_identity"],
        "stf54_extension": test("54", b54, old_x),
        "spatial_hook320_extension": test("320", b320, old_x),
        "stf54_direct_gauge_stability_witness": old_fermion_gauge_witness(next(new54_columns())),
        "spatial_hook320_direct_gauge_stability_witness": old_fermion_gauge_witness(next(new320_columns())),
        "scope": "Complete 605 pure-hook source-coordinate fixed-pair response. Fixed frozen-old and negative-identity coefficients must BOTH equal one. STF54 has a rank-drop but fails that endpoint condition; spatial-hook320 passes it. Neither is a Q-stable gauge complex or full closure.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "dependency_sha256": {
            str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in [ROOT / "scripts/offshell11/p04_new_fermion1408_gamma2_aa_span.py",
                         ROOT / "scripts/offshell11/p04_hook_gauge_extension_rank.py",
                         ROOT / "scripts/offshell11/p04_new_fermion1408_hook_fixed_rank.py",
                         ROOT / "scripts/offshell11/p04_new_fermion1408_hook3_form1_gauge_rank.py"]},
    }
    assert result["stf54_extension"]["gauge_rank"] == 109
    assert result["spatial_hook320_extension"]["gauge_rank"] == 375
    assert not result["stf54_extension"]["fixed_old_coefficient_one_and_negative_identity_one_compatible"]
    assert result["spatial_hook320_extension"]["fixed_old_coefficient_one_and_negative_identity_one_compatible"]
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print({k: (v["gauge_rank"], v["response_rank"], v["scanned_nonzero_rows"], v["kernel"])
           for k, v in result.items() if k.endswith("extension")})


if __name__ == "__main__":
    main()
