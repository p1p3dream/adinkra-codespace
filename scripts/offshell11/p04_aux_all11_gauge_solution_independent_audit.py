#!/usr/bin/env python3
"""Independent old-old fit and exhaustive e0 transverse gauge replay."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
import p04_aux_mixed_gauge_linear_screen as six
import p04_aux_all11_gauge_separator_screen as added
import p04_aux_mixed_y_gauge_independent_audit as dense
from p04_aux_all11_gauge_linear_independent_audit import insert

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOLUTION = BASE / "all11_gauge_solution.json"
FULL = BASE / "all11_gauge_full_e0.json"
OUT = BASE / "all11_gauge_solution_independent_audit.json"
DIMS = {"form0": 1, "form1": 11, "form2": 55, "form3": 165,
        "form4": 330, "form5": 462, "hook1": 65, "hook2": 429,
        "hook3": 1430, "hook4": 3003, "hook5": 4290}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rank(rows):
    basis = {}
    for row in rows:
        insert(row, basis)
    return len(basis)

def main():
    solution = json.loads(SOLUTION.read_text())
    full = json.loads(FULL.read_text())
    assert solution["passed"] and full["passed"]
    den = 38720
    assert full["common_coefficient_denominator"] == den
    coeff = {entry["irrep"]: [[Fraction(v) for v in row]
             for row in entry["coefficient_matrix"]] for entry in solution["per_irrep"]}
    frozen = json.loads(six.FROZEN.read_text())
    wanted = [Fraction(int(x), 32) for group in frozen["groups"]
              for x in group["frozen_numerator_coordinates"]]
    columns = [[Fraction(x) for group in frozen["groups"] for x in group[field]]
               for field in ("gauge_left_coordinates", "gauge_right_coordinates")]
    vector = [Fraction(x) for x in solution["gauge_coefficients"]]
    per = {}
    specs = six.FILES + [(name, rel) for name, _, rel in added.FILES]
    for name, relative in specs:
        report = json.loads((ROOT / relative).read_text())
        matrix = coeff[name]
        assert len(matrix) * len(matrix[0]) == report["candidate_compositions"]
        copies = rank(matrix)
        per[name] = {"copies": copies, "dimension": DIMS[name]}
        for q in range(report["candidate_compositions"]):
            columns.append([Fraction(x) for group in report["groups"]
                            for x in group["candidate_coordinates"][q]])
        vector += [x for row in matrix for x in row]
    assert len(columns) == len(vector) == 114
    actual = [sum(c * column[i] for c, column in zip(vector, columns))
              for i in range(37)]
    assert actual == wanted
    assert sum(x["copies"] for x in per.values()) == 10
    assert sum(x["copies"] * x["dimension"] for x in per.values()) == 2387
    assert {name for name, x in per.items() if x["copies"]} == {
        "form0", "form1", "form2", "form3", "hook1", "hook2", "hook3"}

    scalar = int(coeff["form0"][1][0] * den)
    assert scalar == full["scalar_return_integer_numerator"] == -237600
    assert sum(bool(x) for row in coeff["form0"] for x in row) == 1
    C0 = dense.C @ dense.G[0]
    actions = [dense.G[0] @ dense.G[u] for u in range(11)]
    added.form.RANK = 0
    added.form.TRIPLES = [()]
    for eps in range(32):
        for beta in range(32):
            value = int(C0[beta, eps])
            source = [(j, got, z) for j, got, z in
                      added.form.source_coefficients(added.C, added.G, 1, 0, eps)
                      if got == beta]
            assert source == ([(0, beta, value)] if value else [])
    for alpha in range(32):
        for u in range(11):
            got = next(s for s in range(32) if actions[u][s, alpha])
            value = added.form.y_entry(added.G, added.form.ORDERS[0], (),
                                       0, u, alpha, got)
            assert value == gate.ETA[u] * int(actions[u][got, alpha])
            assert np.count_nonzero(actions[u][:, alpha]) == 1

    gate.COEFF = {name: [[int(v * den) for v in row] for row in coeff[name]]
                  for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3")}
    source_index = []
    for eps in range(32):
        nz = [(beta, int(C0[beta, eps])) for beta in range(32) if C0[beta, eps]]
        assert len(nz) == 1
        source_index.append(nz[0])
    returns = [[next((s, int(actions[u][s, alpha])) for s in range(32)
                     if actions[u][s, alpha]) for u in range(11)] for alpha in range(32)]
    digest = hashlib.sha256()
    support = max_abs = triplets = transverse = 0
    for alpha in range(32):
        for beta in range(32):
            for eps in range(32):
                old = gate.vector(alpha, beta, eps)
                source_value = source_index[eps][1] if source_index[eps][0] == beta else 0
                for u in range(1, 11):
                    selected, word_value = returns[alpha][u]
                    correction = scalar * source_value * gate.ETA[u] * word_value
                    assert old[32 * u + selected] + correction == 0
                    assert all(old[32 * u + s] == 0 for s in range(32) if s != selected)
                    transverse += 32
                selected, word_value = returns[alpha][0]
                longitudinal = old[:32]
                longitudinal[selected] += scalar * source_value * gate.ETA[0] * word_value
                for value in longitudinal:
                    support += bool(value)
                    max_abs = max(max_abs, abs(value))
                    digest.update(struct.pack("<q", value))
                triplets += 1
    assert triplets == full["charge_gauge_triplets"] == 32768
    assert transverse == full["transverse_exact_cells"] == 10485760
    assert support == full["longitudinal_nonzero_cells"]
    assert max_abs == full["longitudinal_max_abs_integer_numerator"]
    assert digest.hexdigest() == full["longitudinal_output_sha256"]

    integer = {name: [[int(v * den) for v in row] for row in matrix]
               for name, matrix in coeff.items() if per[name]["copies"]}
    spot = []
    for alpha, beta, eps, u, s in ((0, 2, 17, 1, 19),
                                   (17, 22, 25, 1, 30),
                                   (7, 13, 23, 3, 9)):
        value, parts = dense.manual_cell(alpha, beta, eps, u, s, integer)
        assert value == 0
        spot.append([alpha, beta, eps, u, s, parts])
    result = {
        "schema": "p04-aux-all11-gauge-solution-independent-audit-v1",
        "passed": True, "old_old_equations": 37,
        "active_types": [name for name, x in per.items() if x["copies"]],
        "copies": 10, "bosonic_dimensions_for_this_solution": 2387,
        "scalar_integer_numerator": scalar,
        "scalar_dense_source_checks": 1024, "scalar_dense_return_checks": 352,
        "full_e0_triplets": triplets, "full_e0_transverse_cells": transverse,
        "full_e0_longitudinal_digest": digest.hexdigest(),
        "dense_gamma_spot_checks": spot,
        "scope": "Independent exact old-old equality and exhaustive p=e0 minimal-gauge descent for the displayed 10-copy solution. Global polynomial covariance and all Q relations remain separate.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (SOLUTION, FULL, six.FROZEN, dense.SOURCE)}}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))

if __name__ == "__main__":
    main()
