#!/usr/bin/env python3
"""Exact quadratic-cover transitions for the near-null spinor and tensor frames."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ROTOR = BASE / "coupled_vector_320_nearnull_rotor_v1.json"
VECTOR = BASE / "coupled_vector_320_nearnull_vector_adapter_v1.json"
FOCK = BASE / "coupled_vector_320_nearnull_galois_fock_v1.json"
OUT = BASE / "coupled_vector_320_nearnull_galois_tensor_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dense(triples, n):
    out = np.zeros((n, n), dtype=np.int64)
    for i, j, value in triples:
        out[i, j] = value
    return out


def main():
    assert not OUT.exists()
    rotor, vector, fock = [json.loads(path.read_text())
                           for path in (ROTOR, VECTOR, FOCK)]
    assert rotor["passed"] and vector["passed"] and fock["passed"]
    s0, s1 = [dense(x, 32) for x in rotor["spin_coefficients_sparse"]]
    n0, n1 = [dense(x, 32) for x in
              rotor["inverse_numerator_coefficients_sparse"]]
    p = [dense(x, 11) for x in vector["P_polynomial_sparse_coefficients"]]
    eye32 = np.eye(32, dtype=np.int64)
    j_num = (n0 + n1) @ (s0 - s1)
    assert np.all(j_num % 2 == 0)
    j = j_num // 2
    assert np.array_equal(j @ j, eye32)
    assert np.array_equal(s0 @ j, s0)
    assert np.array_equal(s1 @ j, -s1)
    assert np.array_equal(n0, -j @ n0)
    assert np.array_equal(n1, j @ n1)
    # L(-t)=R_left L(t)=L(t) R_right, L=P/(2t).
    left = np.eye(11, dtype=np.int64)
    left[0, 0] = -1
    left[1, 1] = left[6, 6] = 0
    left[1, 6] = left[6, 1] = 1
    right = np.eye(11, dtype=np.int64)
    right[1, 1] = right[6, 6] = -1
    for degree, coefficient in enumerate(p):
        assert np.array_equal((-1) ** (degree + 1) * coefficient,
                              left @ coefficient)
        assert np.array_equal((-1) ** (degree + 1) * coefficient,
                              coefficient @ right)
    g, c, _ = scalar.frame()
    gamma_cells = 0
    for a in range(11):
        expected = sum((int(left[a, b]) * g[b] for b in range(11)),
                       np.zeros((32, 32), dtype=np.int64))
        assert np.array_equal(j @ g[a] @ j, expected)
        gamma_cells += 32 * 32
    assert np.array_equal(j.T @ c @ j, -c)
    # R_right is diagonal, so its exterior action is exact on every form axis.
    signs_by_degree = {}
    for degree in (1, 4):
        signs = []
        for axes in itertools.combinations(range(11), degree):
            sign = int(np.prod([right[a, a] for a in axes]))
            assert sign in (-1, 1)
            signs.append(sign)
        signs_by_degree[str(degree)] = {
            "dimension": len(signs),
            "positive": signs.count(1),
            "negative": signs.count(-1),
        }
    # A wrong sign on a radial axis violates both the vector transition
    # and at least one four-form exterior sign.
    mutant = right.copy()
    mutant[1, 1] *= -1
    assert not np.array_equal(p[0], -p[0] @ mutant)
    result = {
        "schema": "coupled-vector-320-nearnull-galois-tensor-v1",
        "passed": True,
        "spinor_transition": "S(-t)=S(t)J; N(-t)=-J N(t)",
        "vector_transition": "L(-t)=R_left L(t)=L(t)R_right",
        "left_vector_signed_permutation": [[int(i), int(j), int(left[i, j])]
                                           for i, j in zip(*np.nonzero(left))],
        "right_vector_diagonal": [int(right[i, i]) for i in range(11)],
        "spinor_involution_square": True,
        "spinor_charge_form_sign": -1,
        "gamma_conjugation_cells_checked": gamma_cells,
        "exterior_sign_counts": signs_by_degree,
        "wrong_radial_sign_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ROTOR, VECTOR, FOCK,
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Quadratic-cover frame transitions and external tensor signs only. They do not give an integral coupled kernel, full regular-superfield descent, or null image Smith valuations.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "exterior_sign_counts": signs_by_degree}))


if __name__ == "__main__":
    main()
