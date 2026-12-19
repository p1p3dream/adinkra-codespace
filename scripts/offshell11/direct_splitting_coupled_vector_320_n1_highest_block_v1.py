#!/usr/bin/env python3
"""Physical active-D highest-factor screen for the null degree-one scalar block."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_source_spinor_factor_physical_v1.json"
TARGET = BASE / "coupled_vector_320_target_projected_spinor_frame_v1.json"
ACTIVE = BASE / "coupled_vector_320_active_derivative_128_to_even_v1.json"
DERIVATIVE = BASE / "coupled_vector_320_physical_derivative_n0_join_v1.json"
OUT = BASE / "coupled_vector_320_n1_highest_block_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    active = json.loads(ACTIVE.read_text())
    derivative = json.loads(DERIVATIVE.read_text())
    assert all(x["passed"] for x in (source, target, active, derivative))
    mapping = derivative["twice_physical_D_active_formal_mapping"]
    by_generator = {j: [(beta, value) for beta, (formal, value) in enumerate(mapping)
                         if formal == j + 16] for j in range(16)}
    assert all(len(x) == 2 for x in by_generator.values())
    unit_d = np.zeros((32, 128, 128), dtype=np.complex128)
    for generator, physical_source, physical_target, real, imag in active["entries"]:
        for beta, value in by_generator[generator]:
            unit_d[beta, physical_source, physical_target] += value * complex(real, imag)
    charge = split.charge_dual()
    d = np.stack([sign * unit_d[beta] for beta, sign in charge])
    assert np.count_nonzero(d) > 0
    _, c, gamma, metric, dual = operator.frame()
    zero = np.zeros((32, 32), dtype=np.complex128)
    operator_cache = {}

    def projected(kind, axes):
        key = (kind, axes)
        if key not in operator_cache:
            if kind == "form":
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw = [zero.copy() for _ in range(11)]
                raw[axes[0]] = c.astype(np.complex128)
            matrices, _ = operator.jet.project(raw, dual, metric)
            operator_cache[key] = [(axis, alpha, beta, value)
                                   for axis, matrix in enumerate(matrices)
                                   for alpha in range(32) for beta in range(32)
                                   if (value := matrix[alpha, beta])]
        return operator_cache[key]

    rows = 11 * 32 * 128
    target_matrix = np.zeros((rows, 8), dtype=np.complex128)
    for column, line in enumerate(target["lines"]):
        for axis, alpha, physical_even, real, imag in line["records"]:
            target_matrix[(axis * 32 + alpha) * 128 + physical_even, column] += complex(real, imag)
    outputs = np.zeros((rows, 5), dtype=np.complex128)
    groups_by_source = []
    for column, line in enumerate(source["lines"]):
        groups = defaultdict(lambda: np.zeros(128, dtype=np.complex128))
        for kind, raw_axes, physical128, real, imag in line["free_records"]:
            groups[(kind, tuple(raw_axes))][physical128] += (
                (8 if kind == "vector" else 1) * complex(real, imag))
        groups_by_source.append(len(groups))
        out = outputs[:, column].reshape(11, 32, 128)
        for (kind, axes), physical128 in groups.items():
            effective = np.einsum("s,bsr->br", physical128, d, optimize=True)
            for axis, alpha, beta, value in projected(kind, axes):
                out[axis, alpha, :] += value * effective[beta, :]
    assert all(np.count_nonzero(outputs[:, j]) for j in range(5))
    combined = np.column_stack((target_matrix, outputs))
    rank_target = np.linalg.matrix_rank(target_matrix)
    rank_augmented = np.linalg.matrix_rank(combined)
    assert rank_target == 8
    # Numerical ranks are only a screen. Exact row and full-image checks follow.
    selected = []
    rank = 0
    for row in range(rows):
        if not np.any(target_matrix[row]):
            continue
        trial = target_matrix[selected + [row], :]
        next_rank = np.linalg.matrix_rank(trial)
        if next_rank > rank:
            selected.append(row)
            rank = next_rank
            if rank == 8:
                break
    assert len(selected) == 8
    small = target_matrix[selected]
    numeric = np.linalg.solve(small, outputs[selected])
    rational = [[(Fraction(float(z.real)).limit_denominator(1 << 20),
                  Fraction(float(z.imag)).limit_denominator(1 << 20))
                 for z in row] for row in numeric]
    denominator = 1
    for row in rational:
        for real, imag in row:
            denominator = np.lcm(denominator, real.denominator)
            denominator = np.lcm(denominator, imag.denominator)
    denominator = int(denominator)
    integer_coeff = np.array([[complex(int(real * denominator), int(imag * denominator))
                               for real, imag in row] for row in rational])
    residual = denominator * outputs - target_matrix @ integer_coeff
    exact_residual_zero = not np.any(residual)
    report = {
        "schema": "coupled-vector-320-n1-highest-block-v1",
        "passed": exact_residual_zero,
        "source_highest_columns": 5,
        "target_highest_columns": 8,
        "source_physical_tensor_groups": groups_by_source,
        "operator_tensor_groups_cached": len(operator_cache),
        "source_output_nonzero_cells": [int(np.count_nonzero(outputs[:, j])) for j in range(5)],
        "target_matrix_rank_screen": int(rank_target),
        "augmented_matrix_rank_screen": int(rank_augmented),
        "selected_raw_rows": selected,
        "rational_coefficient_denominator": denominator,
        "coefficient_numerators": [[[int(z.real), int(z.imag)] for z in row]
                                   for row in integer_coeff],
        "full_raw_image_residual_nonzero_cells": int(np.count_nonzero(residual)),
        "source_output_sha256": hashlib.sha256(np.stack((outputs.real, outputs.imag),
                                                   axis=-1).astype("<i8").tobytes()).hexdigest(),
        "normalization": "Source physical form numerators have denominator 64, vector numerators denominator 8 and are scaled by 8 to common denominator 64. Target highest numerators have denominator 16. Active derivative numerators have denominator 384. Degree-one active-D sign is common and omitted. The displayed coefficient matrix solves scaled raw images against scaled target columns, not canonical DVR entries.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, TARGET, ACTIVE, DERIVATIVE, split.GAMMA,
                          Path(operator.__file__), Path(split.__file__), Path(__file__))},
        "boundary": "Special-null active-sector highest-factor block only. A successful exact full raw image equality certifies its 8-by-5 coefficient matrix in this normalization. It does not include radical off-diagonal terms, regular s-lifts, scalar readout valuation, incoming odd16 or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "passed": exact_residual_zero, "rank": [int(rank_target), int(rank_augmented)],
                      "residual": report["full_raw_image_residual_nonzero_cells"],
                      "groups": len(operator_cache)}))
    assert exact_residual_zero


if __name__ == "__main__":
    main()
