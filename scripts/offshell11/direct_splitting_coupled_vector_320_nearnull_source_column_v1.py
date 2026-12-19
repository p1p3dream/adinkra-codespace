#!/usr/bin/env python3
"""Exact split near-null T320 and L330 on constant four-form source columns."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_source_column_v1.json"
EXTERNALS = ((2, 3, 4, 5), (0, 2, 3, 4), (1, 2, 3, 4))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_by_pairs(b: np.ndarray, left: np.ndarray,
                   right: np.ndarray) -> np.ndarray:
    result = np.zeros((32, 32), dtype=complex)
    for a in range(32):
        for beta in range(a + 1, 32):
            value = b[a, beta]
            if value:
                for rho in range(32):
                    for sigma in range(rho + 1, 32):
                        result[rho, sigma] += value * (
                            left[a, rho] * right[beta, sigma]
                            - left[a, sigma] * right[beta, rho])
    return result


def upper(matrix: np.ndarray) -> np.ndarray:
    return np.triu(matrix, 1)


def main() -> None:
    assert not OUT.exists()
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    identity = np.eye(32, dtype=np.int64)
    assert np.array_equal(g[1] @ g[1], np.zeros_like(identity))
    assert np.array_equal(g[6] @ g[6], np.zeros_like(identity))
    assert np.array_equal(g[1] @ g[6] + g[6] @ g[1], identity)
    g0, g1 = c @ g[1], c @ g[6]
    assert np.array_equal(g0, g0.T) and np.array_equal(g1, g1.T)
    records = []
    total_pair_checks = 0
    mutation_detected = False
    for ext in EXTERNALS:
        b, unprojected = jet.matrices(gamma, c, metric, ext)
        projected, _ = jet.project(unprojected, dual, metric)
        assert np.array_equal(b.T, -b)
        for momentum in (g0, g1):
            target = [matrix @ momentum for matrix in projected]
            trace = sum((metric[a] * dual[a] @ target[a] for a in range(11)),
                        np.zeros((32, 32), dtype=complex))
            assert np.count_nonzero(trace) == 0
        # D_a 1 = G_ab theta_b. The antisymmetric B kills the constant
        # contraction in D_a D_b 1, leaving (G^T B G)_{rho,sigma} theta_rho theta_sigma.
        constant = sum(b[a, beta] * g0[beta, a]
                       for a in range(32) for beta in range(a + 1, 32))
        assert constant == 0
        coeffs = [
            g0.T @ b @ g0,
            g0.T @ b @ g1 + g1.T @ b @ g0,
            g1.T @ b @ g1,
        ]
        direct = [
            wedge_by_pairs(b, g0, g0),
            wedge_by_pairs(b, g0, g1) + wedge_by_pairs(b, g1, g0),
            wedge_by_pairs(b, g1, g1),
        ]
        for matrix, literal in zip(coeffs, direct):
            assert np.array_equal(matrix.T, -matrix)
            assert np.array_equal(upper(matrix), literal)
            total_pair_checks += 32 * 31 // 2
        if ext == EXTERNALS[0]:
            changed = g0.T @ b @ (-g1) + (-g1).T @ b @ g0
            assert np.count_nonzero(coeffs[1]) and not np.array_equal(changed, coeffs[1])
            mutation_detected = True
        records.append({
            "external_fourform_axes": list(ext),
            "B_nonzero": int(np.count_nonzero(b)),
            "T320_theta1_support_by_s_power": [
                sum(int(np.count_nonzero(matrix @ momentum)) for matrix in projected)
                for momentum in (g0, g1)],
            "T320_gamma_trace_zero_by_s_power": [True, True],
            "L330_theta2_support_by_s_power": [
                int(np.count_nonzero(upper(matrix))) for matrix in coeffs],
            "L330_theta2_max_abs_by_s_power": [
                int(np.max(np.maximum(np.abs(matrix.real), np.abs(matrix.imag))))
                for matrix in coeffs],
        })
    assert records[0]["L330_theta2_support_by_s_power"] == [0, 16, 0]
    assert records[1]["L330_theta2_support_by_s_power"] == [8, 0, 8]
    assert records[2]["L330_theta2_support_by_s_power"] == [8, 0, 8]
    assert mutation_detected
    report = {
        "schema": "coupled-vector-320-nearnull-source-column-v1",
        "passed": True,
        "momentum": "p(s)=v1+s*w1, p(s)^2=s",
        "source": "constant scalar component in three literal external four-form columns",
        "source_column_results": records,
        "independent_literal_wedge_coefficient_checks": total_pair_checks,
        "wrong_s_sign_mutation_detected_on_mixed_column": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (jet.cd.GAMMA, Path(jet.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Exact source-side T320/L330 s-polynomial canary. No Fhat(s), C_mix kernel membership, Smith lattice, or off-shell result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "columns": len(records), "pair_checks": total_pair_checks}))


if __name__ == "__main__":
    main()
