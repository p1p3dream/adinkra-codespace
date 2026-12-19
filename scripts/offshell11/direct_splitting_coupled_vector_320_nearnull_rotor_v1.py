#!/usr/bin/env python3
"""Exact polynomial spin rotor from unit timelike to split near-null momentum."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(matrix):
    return [[int(i), int(j), int(matrix[i, j])]
            for i, j in zip(*np.nonzero(matrix))]


def multiply_polynomial(left, right):
    out = [np.zeros((32, 32), dtype=np.int64)
           for _ in range(len(left) + len(right) - 1)]
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i + j] += a @ b
    return out


def main():
    assert not OUT.exists()
    g, c, _ = scalar.frame()
    eye = np.eye(32, dtype=np.int64)
    v, n = g[1], g[6]
    w = v + n
    assert np.array_equal(v @ v, np.zeros_like(eye))
    assert np.array_equal(n @ n, np.zeros_like(eye))
    assert np.array_equal(v @ n + n @ v, eye)
    assert np.array_equal(w @ w, eye)
    assert np.array_equal(g[0] @ w + w @ g[0], np.zeros_like(eye))
    k = 2 * v @ n - eye
    assert np.array_equal(k @ k, eye)
    assert np.all((eye + k) % 2 == 0)
    assert np.all((eye - k) % 2 == 0)
    plus, minus = (eye + k) // 2, (eye - k) // 2
    assert np.array_equal(plus @ plus, plus)
    assert np.array_equal(minus @ minus, minus)
    assert np.array_equal(plus @ minus, np.zeros_like(eye))
    r = eye + w @ g[0]
    r_inverse_numerator = eye - w @ g[0]
    assert np.array_equal(r @ r_inverse_numerator, 2 * eye)
    # Parameter t satisfies s=t^2.  S(t) g0 S(t)^-1 =
    # t^-1 v + t n, hence t times that vector is p(s)=v+s n.
    spin = [plus @ r, minus @ r]
    inverse_numerator = [r_inverse_numerator @ minus,
                         r_inverse_numerator @ plus]
    inverse_identity = multiply_polynomial(spin, inverse_numerator)
    assert all(np.array_equal(actual, expected) for actual, expected in zip(
        inverse_identity, (np.zeros_like(eye), 2 * eye,
                           np.zeros_like(eye))
    ))
    gamma_image = multiply_polynomial([a @ g[0] for a in spin],
                                      inverse_numerator)
    assert all(np.array_equal(actual, expected) for actual, expected in zip(
        gamma_image, (2 * v, np.zeros_like(eye), 2 * n)
    ))
    charge_metric = multiply_polynomial(
        [a.T @ c for a in spin], spin
    )
    assert all(np.array_equal(actual, expected) for actual, expected in zip(
        charge_metric, (np.zeros_like(eye), 2 * c,
                        np.zeros_like(eye))
    ))
    # Distinguish the transverse parameter from a constant unit frame.
    mutant = [spin[0], spin[0]]
    assert not np.array_equal(
        multiply_polynomial([a @ g[0] for a in mutant],
                            inverse_numerator)[2], 2 * n
    )
    result = {
        "schema": "coupled-vector-320-nearnull-rotor-v1",
        "passed": True,
        "near_null_momentum": "p(s)=v1+s*w1, s=t^2",
        "spin_polynomial": "S(t)=(Pplus+t*Pminus)*(I+(v1+w1)*g0)",
        "inverse_numerator": "S(t)^-1=[(I-(v1+w1)*g0)*(Pminus+t*Pplus)]/(2*t)",
        "gamma_identity": "S(t)*g0*S(t)^-1=(v1+t^2*w1)/t",
        "charge_identity": "S(t)^T*C*S(t)=2*t*C",
        "coefficientwise_degrees_checked": [0, 1, 2],
        "spin_coefficients_sparse": [sparse(a) for a in spin],
        "inverse_numerator_coefficients_sparse": [sparse(a)
                                                  for a in inverse_numerator],
        "wrong_constant_frame_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (cd.GAMMA, cd.SCREEN,
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Exact 32-by-32 spinor and vector frame rotor only. Its second-quantized Fock action, integral source graph, Fhat(s) image, and null Smith lattice are not computed.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "spin_terms": [len(x) for x in result["spin_coefficients_sparse"]]}))


if __name__ == "__main__":
    main()
