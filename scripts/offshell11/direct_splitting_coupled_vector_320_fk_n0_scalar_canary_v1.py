#!/usr/bin/env python3
"""Degree-zero 84-contraction canary using the covariant FK charge frame."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ACTIVE = BASE / "coupled_vector_320_active_derivative_84_to_128_v1.json"
FRAME = BASE / "coupled_vector_320_fk_derivative_frame_v1.json"
SOURCE = BASE / "coupled_vector_320_n0_source_physical_contraction_v1.json"
TARGET = BASE / "coupled_vector_320_morita_target_scalar_n0_v1.json"
FK = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = BASE / "coupled_vector_320_fk_n0_scalar_canary_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(raw: np.ndarray) -> np.ndarray:
    return raw[..., 0] + 1j * raw[..., 1]


def main() -> None:
    assert not OUT.exists()
    assert json.loads(FRAME.read_text())["passed"]
    assert json.loads(SOURCE.read_text())["passed"]
    active = np.zeros((16, 84, 128), dtype=np.complex128)
    for a, i, r, re, im in json.loads(ACTIVE.read_text())["entries"]:
        active[a, i, r] += complex(re, im)
    rotor = gaussian(np.frombuffer(FK.read_bytes(), dtype="<i8", count=2048,
                                    offset=176).reshape(32, 32, 2))
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) + 1j * np.rint(inverse2.imag))
    inverse2 = np.rint(inverse2.real) + 1j * np.rint(inverse2.imag)
    raw_s = gaussian(np.array(struct.unpack_from(
        "<2048i", physical.PHYS.read_bytes(), 8)).reshape(32, 32, 2))
    gg = np.array(spinor.read_gamma())
    s = (gg[1] - gg[6]) @ raw_s
    derivative = np.einsum("ab,jb,jir->air", s, inverse2[16:, :], active,
                           optimize=True)
    assert derivative.shape == (32, 84, 128)
    _, c, gamma, metric, dual = operator.frame()
    triples = list(itertools.combinations(range(9), 3))
    images = np.zeros((11, 32, 128, 2), dtype=np.complex128)
    for null_leg in range(2):
        for i, triple in enumerate(triples):
            _, raw = operator.jet.matrices(gamma, c, metric,
                                           (null_leg, *(a + 2 for a in triple)))
            projected, _ = operator.jet.project(raw, dual, metric)
            images[..., null_leg] += np.einsum(
                "aib,br->air", np.stack(projected), derivative[:, i, :])

    basis = json.loads(TARGET.read_text())["basis_support_one_copy"]
    phases, _ = spinor.phase_adapter(spinor.read_gamma())
    reverse = gaussian(np.array(struct.unpack_from(
        "<2048q", physical.JOIN.read_bytes(), 176)).reshape(32, 32, 2))
    target = np.zeros((11, 32, 128, 2), dtype=np.complex128)
    for copy in range(2):
        for v, a, u, b, value in basis:
            for axis, vector_value in physical.vector_numerators(v):
                for j, physical_value in physical.vector_numerators(u):
                    if j >= 8:
                        continue
                    for beta in range(16):
                        z = reverse[16 + beta, b]
                        if z:
                            target[axis + 2, copy * 16 + a,
                                   j * 16 + beta, copy] += (
                                value * phases[a] * vector_value
                                * phases[b] * physical_value * z)
    target = np.einsum("ij,ajrc->airc", c, target)
    assert [np.count_nonzero(target[..., j]) for j in range(2)] == [2304, 2304]
    assert [np.count_nonzero(images[..., j]) for j in range(2)] == [2304, 2304]
    coefficients = np.zeros((2, 2), dtype=np.complex128)
    for row in range(2):
        flat = target[..., row].reshape(-1)
        index = int(np.flatnonzero(flat)[0])
        for column in range(2):
            coefficients[row, column] = images[..., column].reshape(-1)[index] / flat[index]
    assert np.array_equal(images, np.einsum("airc,cb->airb", target, coefficients))
    assert np.array_equal(coefficients, np.array([[-2464j, -2464j], [0, 0]]))
    assert np.array_equal(images[..., 0], images[..., 1])
    assert np.count_nonzero(images) == 4608
    report = {
        "schema": "coupled-vector-320-fk-n0-scalar-canary-v1",
        "passed": True,
        "orthonormal_null_leg_diagnostic_columns": 2,
        "target_scalar_basis_rows": 2,
        "raw_coefficient_matrix": [[[int(z.real), int(z.imag)] for z in row]
                                   for row in coefficients],
        "raw_rank": 1,
        "exact_full_target_tensor_equality_cells": int(images.size),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (ACTIVE, FRAME, SOURCE, TARGET, FK, physical.PHYS,
                          physical.JOIN, Path(operator.__file__),
                          Path(spinor.__file__), Path(__file__))},
        "boundary": "Exact raw degree-zero orthonormal-null-leg canary using the covariant FK charge frame, with common source and derivative denominators suppressed. The abstract null-leg-to-orthonormal frame and complete regular-DVR constraint are not included. This is not a Smith valuation, intrinsic image result, physical head, or irreducibility theorem.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "matrix": report["raw_coefficient_matrix"]}))


if __name__ == "__main__":
    main()
