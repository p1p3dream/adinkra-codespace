#!/usr/bin/env python3
"""Exact near-null minimal-Fock T320 and L330 source-column polynomial join."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
ROTOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_v1.json"
GENERATOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_fock_generators_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_fock_source_join_v1.json"
PROBES = (((1, 3, 5, 7), 38632), ((0, 2, 3, 4), 27030),
          ((0, 1, 2, 3), 38632))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dense(triples):
    matrix = np.zeros((32, 32), dtype=np.int64)
    for i, j, value in triples:
        matrix[i, j] = value
    return matrix


def clean(output):
    return {key: value for key, value in output.items() if value}


def add(output, other, factor):
    for key, value in other.items():
        output[key] += factor * value


def d_action(label, state, matrix):
    output = defaultdict(int)
    for canonical in np.flatnonzero(matrix[label]):
        coefficient, target = fock.generator_action(int(canonical), state)
        if coefficient:
            output[target] += int(matrix[label, canonical]) * coefficient
    return clean(output)


def scalar_action(b, state, matrix):
    output = defaultdict(int)
    first = [d_action(label, state, matrix) for label in range(32)]
    for a in range(32):
        for beta in range(a + 1, 32):
            coefficient = int(b[a, beta])
            if coefficient:
                for middle, inner in first[beta].items():
                    for target, outer in d_action(a, middle, matrix).items():
                        output[target] += coefficient * inner * outer
    return clean(output)


def divergence_action(b, state, matrix):
    output = defaultdict(int)
    first = [d_action(label, state, matrix) for label in range(32)]
    for a in range(32):
        for beta in range(32):
            coefficient = int(b[a, beta])
            if coefficient:
                for middle, inner in first[beta].items():
                    for target, outer in d_action(a, middle, matrix).items():
                        output[target] += coefficient * inner * outer
    return clean(output)


def target_action(projected, state, matrix):
    output = defaultdict(int)
    first = [d_action(label, state, matrix) for label in range(32)]
    for axis in range(11):
        for alpha in range(32):
            for beta in range(32):
                value = projected[axis][alpha, beta]
                if value:
                    assert value.imag == 0 and value.real == int(value.real)
                    for target, coefficient in first[beta].items():
                        output[axis, alpha, target] += int(value.real) * coefficient
    return clean(output)


def interpolate(evaluations, quadratic):
    keys = set().union(*(set(row) for row in evaluations))
    out = [defaultdict(int) for _ in range(3 if quadratic else 2)]
    for key in keys:
        f0, f1, f2 = [row.get(key, 0) for row in evaluations]
        if quadratic:
            assert (f2 - 2 * f1 + f0) % 2 == 0
            c2 = (f2 - 2 * f1 + f0) // 2
            c1 = f1 - f0 - c2
            for power, value in enumerate((f0, c1, c2)):
                if value:
                    out[power][key] = value
        else:
            assert f2 - 2 * f1 + f0 == 0
            for power, value in enumerate((f0, f1 - f0)):
                if value:
                    out[power][key] = value
    return [clean(row) for row in out]


def main():
    assert not OUT.exists()
    for path in (ROTOR, GENERATOR):
        assert json.loads(path.read_text())["passed"]
    rotor = json.loads(ROTOR.read_text())
    g, c, _ = scalar.frame()
    gamma = [g[0]]
    metric = [1]
    for axis in range(1, 6):
        gamma.extend((g[axis] + g[axis + 5],
                      g[axis] - g[axis + 5]))
        metric.extend((1, -1))
    dual = [c @ x @ (-c) for x in gamma]
    transport = np.zeros((32, 32), dtype=np.int64)
    for physical, (canonical, sign) in enumerate(cd.charge_dual()):
        transport[physical, canonical] = sign
    inverse_num = [dense(triples) for triples in
                   rotor["inverse_numerator_coefficients_sparse"]]
    # Physical Dtilde labels, canonical unit-Fock generator columns.
    matrices = [matrix.T @ transport for matrix in inverse_num]
    reports = []
    for axes, state in PROBES:
        b, unprojected = jet.matrices(gamma, c, metric, axes)
        projected, _ = jet.project(unprojected, dual, metric)
        assert np.array_equal(b.T, -b)
        target_evaluations = []
        scalar_evaluations = []
        divergence_checks = 0
        for t in (0, 1, 2):
            matrix = matrices[0] + t * matrices[1]
            target = target_action(projected, state, matrix)
            readout = scalar_action(b, state, matrix)
            divergence = divergence_action(b, state, matrix)
            assert divergence == {key: 2 * value
                                  for key, value in readout.items()}
            target_evaluations.append(target)
            scalar_evaluations.append(readout)
            divergence_checks += len(set(divergence) | set(readout))
        target_coeffs = interpolate(target_evaluations, quadratic=False)
        scalar_coeffs = interpolate(scalar_evaluations, quadratic=True)
        minus_matrix = matrices[0] - matrices[1]
        minus_target = target_action(projected, state, minus_matrix)
        minus_scalar = scalar_action(b, state, minus_matrix)
        expected_target = defaultdict(int)
        expected_scalar = defaultdict(int)
        for power, row in enumerate(target_coeffs):
            add(expected_target, row, (-1) ** power)
        for power, row in enumerate(scalar_coeffs):
            add(expected_scalar, row, (-1) ** power)
        assert minus_target == clean(expected_target)
        assert minus_scalar == clean(expected_scalar)
        # A wrong transverse sign reverses a genuine mixed coefficient.
        assert scalar_coeffs[1] or target_coeffs[1]
        reports.append({
            "external_fourform_orthonormal_axes": list(axes),
            "source_fock_state": state,
            "T320_output_keys_by_t_power": [len(row) for row in target_coeffs],
            "L330_output_keys_by_t_power": [len(row) for row in scalar_coeffs],
            "L330_coefficients": [[[key, value] for key, value in sorted(row.items())]
                                   for row in scalar_coeffs],
            "divergence_equals_two_L330_checks": divergence_checks,
            "target_degree_at_most_one": True,
            "scalar_degree_at_most_two": True,
            "minus_t_holdout_exact": True,
        })
    assert reports[2]["L330_output_keys_by_t_power"] == [0, 6, 0]
    result = {
        "schema": "coupled-vector-320-nearnull-fock-source-join-v1",
        "passed": True,
        "momentum": "p(s)=v1+s*w1 with s=t^2",
        "derivative_normalization": "Dtilde=sqrt(2)*Dphysical",
        "probe_columns": reports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ROTOR, GENERATOR, cd.GAMMA,
                                      Path(jet.__file__), Path(scalar.__file__),
                                      Path(fock.__file__), Path(cd.__file__),
                                      Path(__file__))},
        "boundary": "Three unconstrained minimal-Fock source columns only. It does not construct the transported coupled kernel, full Fhat(s), integral regular-superfield source, or null image lattice.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "target_supports": [r["T320_output_keys_by_t_power"]
                                          for r in reports],
                      "scalar_supports": [r["L330_output_keys_by_t_power"]
                                          for r in reports]}))


if __name__ == "__main__":
    main()
