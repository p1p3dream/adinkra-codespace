#!/usr/bin/env python3
"""Exact FK active-factor maps on the degree-four five even highest spaces."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PHYSICAL = BASE / "coupled_vector_320_even_factor_degree4_physical_v1.json"
ACTIVE44 = BASE / "coupled_vector_320_active_derivative_44_to_128_v1.json"
ACTIVE84 = BASE / "coupled_vector_320_active_derivative_84_to_128_v1.json"
FRAME = BASE / "coupled_vector_320_fk_derivative_frame_v1.json"
FK = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = BASE / "coupled_vector_320_fk_degree4_factor_block_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_rank(matrix: np.ndarray) -> tuple[int, list[int]]:
    work = [[Fraction(int(z.real)) + 1j * Fraction(int(z.imag))
             for z in row] for row in matrix]
    # The present coefficient arrays are pure imaginary Gaussian integers.
    assert all(z.real == 0 for row in work for z in row)
    a = [[Fraction(int(matrix[i, j].imag)) for j in range(matrix.shape[1])]
         for i in range(matrix.shape[0])]
    rank = 0
    pivots = []
    for col in range(matrix.shape[1]):
        pivot = next((row for row in range(rank, len(a)) if a[row][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        value = a[rank][col]
        a[rank] = [z / value for z in a[rank]]
        for row in range(len(a)):
            if row != rank and a[row][col]:
                value = a[row][col]
                a[row] = [a[row][j] - value * a[rank][j]
                          for j in range(matrix.shape[1])]
        pivots.append(col)
        rank += 1
    return rank, pivots


def main() -> None:
    assert not OUT.exists()
    physical_basis = json.loads(PHYSICAL.read_text())
    assert physical_basis["passed"]
    active = np.zeros((16, 128, 128), dtype=np.complex128)
    for path, offset in ((ACTIVE44, 0), (ACTIVE84, 44)):
        data = json.loads(path.read_text())
        assert data["passed"]
        for generator, source, target, real, imag in data["entries"]:
            active[generator, offset + source, target] += complex(real, imag)
    raw = np.frombuffer(FK.read_bytes(), dtype="<i8", count=2048,
                        offset=176).reshape(32, 32, 2)
    rotor = raw[..., 0] + 1j * raw[..., 1]
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) + 1j * np.rint(inverse2.imag))
    inverse2 = np.rint(inverse2.real) + 1j * np.rint(inverse2.imag)
    raw_s = np.array(struct.unpack_from("<2048i", physical.PHYS.read_bytes(), 8))
    raw_s = raw_s.reshape(32, 32, 2)
    raw_s = raw_s[..., 0] + 1j * raw_s[..., 1]
    gg = np.array(spinor.read_gamma())
    s = (gg[1] - gg[6]) @ raw_s
    derivative = np.einsum("ab,jb,jir->air", s, inverse2[16:, :], active,
                           optimize=True)
    _, c, gamma, metric, dual = operator.frame()
    zero = np.zeros((32, 32), dtype=np.complex128)
    cache = {}

    def projected(kind: str, axes: tuple[int, ...]):
        key = (kind, axes)
        if key not in cache:
            if kind == "form":
                _, raw_operator = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw_operator = [zero.copy() for _ in range(11)]
                raw_operator[axes[0]] = c.astype(np.complex128)
            matrices, _ = operator.jet.project(raw_operator, dual, metric)
            cache[key] = [(axis, alpha, beta, value)
                          for axis, matrix in enumerate(matrices)
                          for alpha in range(32) for beta in range(32)
                          if (value := matrix[alpha, beta])]
        return cache[key]

    blocks = []
    for source_block, target_block in zip(physical_basis["source"],
                                          physical_basis["target"]):
        assert source_block["weight_doubled"] == target_block["weight_doubled"]
        source_lines = source_block["lines"]
        target_lines = target_block["lines"]
        rows = 11 * 32 * 128
        target_matrix = np.zeros((rows, len(target_lines)), dtype=np.complex128)
        for col, line in enumerate(target_lines):
            for axis, alpha, physical_odd, real, imag in line["records"]:
                target_matrix[(axis * 32 + alpha) * 128 + physical_odd, col] += (
                    complex(real, imag))
        outputs = np.zeros((rows, len(source_lines)), dtype=np.complex128)
        groups_by_source = []
        for col, line in enumerate(source_lines):
            groups = defaultdict(lambda: np.zeros(128, dtype=np.complex128))
            for kind, axes, physical_even, real, imag in line["records"]:
                groups[(kind, tuple(axes))][physical_even] += complex(real, imag)
            groups_by_source.append(len(groups))
            out = outputs[:, col].reshape(11, 32, 128)
            for (kind, axes), vector in groups.items():
                effective = np.einsum("s,bsr->br", vector, derivative,
                                      optimize=True)
                for axis, alpha, beta, value in projected(kind, axes):
                    out[axis, alpha, :] += value * effective[beta, :]
        selected = []
        numeric_rank = 0
        for row in range(rows):
            if not np.any(target_matrix[row]):
                continue
            candidate = target_matrix[selected + [row], :]
            new_rank = np.linalg.matrix_rank(candidate)
            if new_rank > numeric_rank:
                selected.append(row)
                numeric_rank = new_rank
                if new_rank == len(target_lines):
                    break
        assert len(selected) == len(target_lines)
        numeric = np.linalg.solve(target_matrix[selected], outputs[selected])
        rational = [[(Fraction(float(z.real)).limit_denominator(1 << 20),
                      Fraction(float(z.imag)).limit_denominator(1 << 20))
                     for z in row] for row in numeric]
        denominator = 1
        for row in rational:
            for real, imag in row:
                denominator = int(np.lcm(denominator, real.denominator))
                denominator = int(np.lcm(denominator, imag.denominator))
        coefficient = np.array([[complex(int(real * denominator),
                                         int(imag * denominator))
                                 for real, imag in row] for row in rational])
        residual = denominator * outputs - target_matrix @ coefficient
        rank, pivots = exact_rank(coefficient)
        blocks.append({
            "weight_doubled": source_block["weight_doubled"],
            "source_columns": len(source_lines),
            "target_rows": len(target_lines),
            "source_tensor_groups": groups_by_source,
            "source_image_nonzero_cells": [int(np.count_nonzero(outputs[:, j]))
                                           for j in range(len(source_lines))],
            "coefficient_denominator": denominator,
            "coefficient_numerators": [[[int(z.real), int(z.imag)] for z in row]
                                       for row in coefficient],
            "exact_coefficient_rank": rank,
            "exact_pivot_columns": pivots,
            "full_tensor_residual_nonzero_cells": int(np.count_nonzero(residual)),
            "source_output_sha256": hashlib.sha256(
                np.stack((outputs.real, outputs.imag), axis=-1)
                .astype("<i8").tobytes()).hexdigest(),
        })
    assert all(block["full_tensor_residual_nonzero_cells"] == 0
               for block in blocks)
    report = {
        "schema": "coupled-vector-320-fk-degree4-factor-block-v1",
        "passed": True,
        "blocks": blocks,
        "operator_tensor_groups_cached": len(cache),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PHYSICAL, ACTIVE44, ACTIVE84, FRAME, FK,
                          physical.PHYS, Path(operator.__file__),
                          Path(spinor.__file__), Path(__file__))},
        "boundary": "Exact special-null active-factor highest maps on the five degree-four even types, with full raw tensor inclusion checked. The complete degree-four scalar block also requires radical Clebsch normalization and off-diagonal couplings. The regular-DVR Smith valuation, scalar readout, incoming charges and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "ranks": [(b["exact_coefficient_rank"], b["source_columns"])
                                for b in blocks],
                      "residuals": [b["full_tensor_residual_nonzero_cells"]
                                    for b in blocks]}))


if __name__ == "__main__":
    main()
