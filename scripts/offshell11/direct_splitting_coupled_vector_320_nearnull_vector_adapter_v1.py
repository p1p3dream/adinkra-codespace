#!/usr/bin/env python3
"""Exact Laurent vector adapter and exterior-form pole bound near null momentum."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
ROTOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_vector_adapter_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dense(triples):
    out = np.zeros((32, 32), dtype=np.int64)
    for i, j, value in triples:
        out[i, j] = value
    return out


def sparse(matrix):
    return [[int(i), int(j), int(matrix[i, j])]
            for i, j in zip(*np.nonzero(matrix))]


def main():
    assert not OUT.exists()
    rotor = json.loads(ROTOR.read_text())
    assert rotor["passed"]
    g, _, _ = scalar.frame()
    spin = [dense(x) for x in rotor["spin_coefficients_sparse"]]
    numerator = [dense(x) for x in
                 rotor["inverse_numerator_coefficients_sparse"]]
    # P(t)=2t L(t), with S(t) g_a N(t)=P_a^b(t) g_b.
    p = [np.zeros((11, 11), dtype=np.int64) for _ in range(3)]
    p[0][0, 1] = 2
    p[2][0, 6] = 2
    p[1][1, 0] = p[1][6, 0] = -1
    p[0][1, 1] = 1
    p[0][6, 1] = -1
    p[2][1, 6] = -1
    p[2][6, 6] = 1
    for axis in range(11):
        if axis not in (0, 1, 6):
            p[1][axis, axis] = 2
    checked = 0
    for axis in range(11):
        actual = [np.zeros((32, 32), dtype=np.int64)
                  for _ in range(3)]
        for i, left in enumerate(spin):
            for j, right in enumerate(numerator):
                actual[i + j] += left @ g[axis] @ right
        expected = [sum((int(p[k][axis, beta]) * g[beta]
                         for beta in range(11)),
                        np.zeros((32, 32), dtype=np.int64))
                    for k in range(3)]
        assert all(np.array_equal(a, b) for a, b in zip(actual, expected))
        checked += 3 * 32 * 32
    # H_ab={g_a,g_b}; L H L^T=H.  Clear the 2t denominator.
    h = np.zeros((11, 11), dtype=np.int64)
    h[0, 0] = 2
    for axis in range(1, 6):
        h[axis, axis + 5] = h[axis + 5, axis] = 1
    metric = [np.zeros((11, 11), dtype=np.int64)
              for _ in range(5)]
    for i, a in enumerate(p):
        for j, b in enumerate(p):
            metric[i + j] += a @ h @ b.T
    assert all(np.array_equal(actual, 4 * h if k == 2 else
                              np.zeros_like(h))
               for k, actual in enumerate(metric))
    assert np.linalg.matrix_rank(p[0].astype(float)) == 1
    # The only negative Laurent coefficient is rank one.  In every
    # exterior power at most one factor can use it nontrivially.
    result = {
        "schema": "coupled-vector-320-nearnull-vector-adapter-v1",
        "passed": True,
        "laurent_definition": "L(t)=P(t)/(2t)",
        "P_polynomial_sparse_coefficients": [sparse(x) for x in p],
        "leading_pole_coefficient_rank": 1,
        "vector_and_dual_vector_max_frame_pole_in_t": 1,
        "fourform_and_dual_fourform_max_frame_pole_in_t": 1,
        "gamma_coefficient_cells_checked": checked,
        "metric_polynomial_coefficients_checked": 5,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ROTOR, Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "External vector/form frame-transport pole bound only. Normalized spinor/derivative factors, coupled graph denominators, Fhat image and intrinsic null Smith valuations remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "pole_rank": 1,
                      "gamma_cells": checked}))


if __name__ == "__main__":
    main()
