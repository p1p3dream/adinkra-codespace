#!/usr/bin/env python3
"""Exact transverse vector and three-form bridge to the physical Spin9 frame."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as physical
import p06_grade24_h3_type768_highest_gate as weights
import vector_grade14_transverse_scalar_coordinate_charge_dual as pinned

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_transverse_form_frame_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def minor3(matrix: np.ndarray, rows: tuple[int, ...], cols: tuple[int, ...]) -> complex:
    a, b, c = rows
    x, y, z = cols
    return (matrix[a, x] * (matrix[b, y] * matrix[c, z] - matrix[b, z] * matrix[c, y])
            - matrix[a, y] * (matrix[b, x] * matrix[c, z] - matrix[b, z] * matrix[c, x])
            + matrix[a, z] * (matrix[b, x] * matrix[c, y] - matrix[b, y] * matrix[c, x]))


def wedge3(matrix: np.ndarray) -> np.ndarray:
    triples = list(itertools.combinations(range(9), 3))
    return np.array([[minor3(matrix, row, col) for col in triples] for row in triples],
                    dtype=np.complex128)


def main() -> None:
    assert not OUT.exists()
    assert sha(pinned.GAMMA) == pinned.GAMMA_SHA
    assert sha(pinned.SCREEN) == pinned.SCREEN_SHA
    screen = json.loads(pinned.SCREEN.read_text())
    assert screen["passed"]
    order = weights.PHYSICAL_GAMMA_INDEX
    coeff = np.array([[complex(*row.get(str(j), [0, 0])) for j in order]
                      for row in screen["physical_to_canonical_screen"]], dtype=np.complex128)
    numerator = np.rint(2 * np.linalg.inv(coeff).real).astype(np.int64) + \
        1j * np.rint(2 * np.linalg.inv(coeff).imag).astype(np.int64)
    identity = np.eye(9, dtype=np.complex128)
    assert np.array_equal(coeff @ numerator, 2 * identity)
    assert np.array_equal(numerator @ coeff, 2 * identity)
    gamma, _, h = physical.frame()
    for i, label in enumerate(order):
        assert np.array_equal(2 * gamma[label], sum((numerator[i, j] * h[j]
                                                    for j in range(9)), np.zeros((32, 32))))
    forward = wedge3(numerator)
    backward = wedge3(coeff)
    assert np.array_equal(backward @ forward, 8 * np.eye(84))
    assert np.array_equal(forward @ backward, 8 * np.eye(84))
    mutated = numerator.copy()
    mutated[0, 0] += 1
    assert not np.array_equal(coeff @ mutated, 2 * identity)
    nonzero_by_abstract_triple = [int(np.count_nonzero(forward[:, j])) for j in range(84)]
    report = {
        "schema": "coupled-vector-320-transverse-form-frame-join-v1",
        "passed": True,
        "abstract_vector_gamma_order": list(order),
        "vector_inverse_denominator": 2,
        "three_form_inverse_denominator": 8,
        "vector_inverse_numerator": [[[int(z.real), int(z.imag)] for z in row]
                                     for row in numerator],
        "gamma_matrix_cells_checked": 9 * 32 * 32,
        "wedge3_matrix_cells_checked": 84 * 84,
        "wedge3_nonzero_cells": int(np.count_nonzero(forward)),
        "wedge3_support_range_per_abstract_triple": [min(nonzero_by_abstract_triple),
                                                        max(nonzero_by_abstract_triple)],
        "wedge3_forward_backward_product": 8,
        "one_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (pinned.GAMMA, pinned.SCREEN, Path(physical.__file__),
                          Path(weights.__file__), Path(__file__))},
        "boundary": "Exact transverse 9-vector and exterior-three 84 frame bridge. The two external null legs, physical active 44+84|128 Clebsch mapping, coupled D map, and integral Smith lattice remain separate joins.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "wedge3_nonzero": report["wedge3_nonzero_cells"],
                      "support_range": report["wedge3_support_range_per_abstract_triple"]}))


if __name__ == "__main__":
    main()
