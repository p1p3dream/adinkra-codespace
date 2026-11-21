#!/usr/bin/env python3
"""Independent exact W320 bilinear and highest-covector replay."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta9_w320_dual_pairing.json"
HIGHEST = BASE / "theta9_w320_physical_highest.json"
OUT = BASE / "theta9_w320_dual_pairing_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary = json.loads(PRIMARY.read_text())
    highest = json.loads(HIGHEST.read_text())
    assert primary["passed"] and highest["passed"]
    g, c, h = scalar.frame()
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = np.diag([1, -1]+[1]*9)
    charge = -c
    B = np.kron(metric, charge)
    assert np.array_equal(B@B, -np.eye(352))
    dual = [c@matrix@(-c) for matrix in gamma]
    projector = np.kron(np.eye(11, dtype=complex), 11*np.eye(32, dtype=complex))
    for a, b in itertools.product(range(11), repeat=2):
        projector[a*32:(a+1)*32, b*32:(b+1)*32] -= metric[b,b]*dual[a]@dual[b]
    assert np.array_equal(projector@projector, 11*projector)
    assert np.array_equal(projector.T@B, B@projector)
    assert np.trace(projector) == 3520
    lie_checks = 0
    for i, j in itertools.combinations(range(9), 2):
        vector = np.zeros((11, 11), dtype=complex)
        vector[2+i, 2+j] = 1
        vector[2+j, 2+i] = -1
        spin = -((h[i]@h[j])/2).T
        action = np.kron(vector, np.eye(32))+np.kron(np.eye(11), spin)
        assert not np.any(action.T@B+B@action)
        lie_checks += 1
    assert lie_checks == 36
    rows = {}
    for label, block in highest["blocks"].items():
        covectors = []
        for index in block["selected_independent_seed_indices"]:
            vector = np.zeros(352, dtype=complex)
            for a, alpha, re, im in block["projected_basis_sparse"][index]:
                vector[a*32+alpha] = complex(re, im)
            covector = vector@B
            assert np.array_equal(covector@projector, 11*covector)
            sparse = [[i, int(round(value.real)), int(round(value.imag))]
                      for i, value in enumerate(covector) if value]
            assert sparse == primary["highest_covectors"][label]["covector_rows"][len(covectors)]
            covectors.append(sparse)
        rows[label] = len(covectors)
    assert rows == {"16": 4, "128": 2}
    mutant = B.copy()
    mutant[0,0] += 1
    vector = np.zeros((11,11), dtype=complex)
    vector[2,3] = 1
    vector[3,2] = -1
    action = np.kron(vector, np.eye(32))+np.kron(np.eye(11), -((h[0]@h[1])/2).T)
    mutation = int(np.count_nonzero(action.T@mutant+mutant@action))
    assert mutation == primary["single_entry_mutation_residuals"] == 1
    report = {
        "schema": "direct-splitting-fourform330-theta9-w320-pairing-independent-audit-v1",
        "passed": True,
        "full_projector_rank_from_trace": 320,
        "B_squared_minus_identity": True,
        "projector_polynomial_and_B_self_adjoint": True,
        "all_36_cartesian_lie_checks_zero": True,
        "highest_covector_counts": rows,
        "highest_covector_sparse_rows_exact_match": True,
        "single_entry_mutation_nonzero": mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (PRIMARY, HIGHEST)},
        "scope": "W320 bilinear, projector and six highest covectors. Pairing with complete theta-nine exterior highest copies and theta-ten lift remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
