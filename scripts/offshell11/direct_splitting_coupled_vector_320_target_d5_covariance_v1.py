#!/usr/bin/env python3
"""Exact target-index and Fock D5 covariance on the two 120 endpoint columns."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_external_d5_roots_v1 as external
import direct_splitting_coupled_vector_320_spin10_120_endpoint_readout_v1 as endpoint
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_target_d5_covariance_v1.json"
ENDPOINT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_endpoint_readout_v1.json"
FOCK_LIFT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_d5_lift_v1.json"
EXTERNAL_ROOTS = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_external_d5_roots_v1.json"
STATES = (27030, 38505)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frame_change() -> tuple[np.ndarray, np.ndarray]:
    matrix = np.zeros((11, 11), dtype=np.int64)
    inverse_twice = np.zeros((11, 11), dtype=np.int64)
    matrix[0, 0] = 1
    inverse_twice[0, 0] = 2
    for axis in range(1, 6):
        plus, minus = 2 * axis - 1, 2 * axis
        matrix[plus, axis] = matrix[plus, axis + 5] = 1
        matrix[minus, axis] = 1
        matrix[minus, axis + 5] = -1
        inverse_twice[axis, plus] = inverse_twice[axis, minus] = 1
        inverse_twice[axis + 5, plus] = 1
        inverse_twice[axis + 5, minus] = -1
    assert np.array_equal(
        inverse_twice @ matrix, 2 * np.eye(11, dtype=np.int64)
    )
    return matrix, inverse_twice


def source_column(state: int, gamma, c, metric, dual, transport):
    result = defaultdict(int)
    for axes, sign in endpoint.highest_source_terms():
        _, unprojected = jet.matrices(gamma, c, metric, axes)
        projected, _ = jet.project(unprojected, dual, metric)
        for key, value in endpoint.projected_source_column(
            projected, state, transport
        ).items():
            result[key] += sign * value
    return {key: value for key, value in result.items() if value}


def fock_quadratic(terms, state: int) -> dict[int, int]:
    result = defaultdict(int)
    for left, right, value in terms:
        first, middle = fock.generator_action(right, state)
        if first:
            second, target = fock.generator_action(left, middle)
            if second:
                result[target] += value * first * second
    return {key: value for key, value in result.items() if value}


def apply_target(source, vector4, spinor4, fock_terms):
    output = defaultdict(int)
    fock_cache = {}
    for (axis, alpha, state), coefficient in source.items():
        for target in range(11):
            value = vector4[target, axis]
            if value:
                output[(target, alpha, state)] += coefficient * int(value)
        for beta in range(32):
            value = spinor4[beta, alpha]
            if value:
                output[(axis, beta, state)] += coefficient * int(value)
        if state not in fock_cache:
            fock_cache[state] = fock_quadratic(fock_terms, state)
        for target, value in fock_cache[state].items():
            output[(axis, alpha, target)] += coefficient * value
    return {key: value for key, value in output.items() if value}


def main() -> None:
    assert not OUT.exists()
    for path in (ENDPOINT, FOCK_LIFT, EXTERNAL_ROOTS):
        assert json.loads(path.read_text())["passed"]
    g, c, _ = scalar.frame()
    gamma = [g[0]]
    metric = [1]
    for axis in range(1, 6):
        gamma.extend((g[axis] + g[axis + 5], g[axis] - g[axis + 5]))
        metric.extend((1, -1))
    dual = [c @ matrix @ (-c) for matrix in gamma]
    transport_map = cd.charge_dual()
    transport = np.zeros((32, 32), dtype=np.int64)
    for physical, (canonical, sign) in enumerate(transport_map):
        transport[physical, canonical] = sign
    gram = transport.T @ (-c @ g[0]) @ transport
    assert np.array_equal(gram @ gram, np.eye(32, dtype=np.int64))
    frame, inverse_twice = frame_change()
    columns = {
        state: source_column(state, gamma, c, metric, dual, transport_map)
        for state in STATES
    }
    assert [len(columns[state]) for state in STATES] == [34, 34]
    root_checks = cartan_checks = 0
    wrong_vector_variance_detected = False
    for pair in external.ROOT_PAIRS:
        spinor = g[pair[0]] @ g[pair[1]]
        vector_null = np.zeros((11, 11), dtype=np.int64)
        for source, (target, value) in external.vector_root(spinor, g).items():
            vector_null[target, source] = value
        # Four times the upper-vector action in the orthonormal frame.
        vector4 = 2 * inverse_twice.T @ vector_null @ frame.T
        wrong_lower4 = -2 * frame @ vector_null.T @ inverse_twice
        canonical = transport.T @ spinor @ transport
        quadratic = canonical @ gram
        assert np.array_equal(quadratic, -quadratic.T)
        terms = [
            (i, j, int(quadratic[i, j]))
            for i in range(32) for j in range(32) if quadratic[i, j]
        ]
        assert len(terms) == 8
        for state, column in columns.items():
            assert not apply_target(column, vector4, 4 * spinor, terms)
            if apply_target(column, wrong_lower4, 4 * spinor, terms):
                wrong_vector_variance_detected = True
            root_checks += 1
    assert wrong_vector_variance_detected
    for axis in range(1, 6):
        spinor = g[axis] @ g[axis + 5] - g[axis + 5] @ g[axis]
        if axis == 1:
            spinor = -spinor
        vector_null = np.zeros((11, 11), dtype=np.int64)
        for source in range(11):
            commutator = spinor @ g[source] - g[source] @ spinor
            matches = [
                (target, value)
                for target in range(11) for value in (-2, -1, 1, 2)
                if np.array_equal(commutator, value * g[target])
            ]
            if np.any(commutator):
                assert len(matches) == 1
                target, value = matches[0]
                vector_null[target, source] = value
        vector4 = 2 * inverse_twice.T @ vector_null @ frame.T
        canonical = transport.T @ spinor @ transport
        quadratic = canonical @ gram
        terms = [
            (i, j, int(quadratic[i, j]))
            for i in range(32) for j in range(32) if quadratic[i, j]
        ]
        assert len(terms) == 32
        highest_weight = (2, 2, 2, 0, 0)[axis - 1]
        for state, column in columns.items():
            actual = apply_target(column, vector4, 4 * spinor, terms)
            expected = {
                key: 4 * highest_weight * value
                for key, value in column.items() if highest_weight
            }
            assert actual == expected
            cartan_checks += 1
    assert root_checks == cartan_checks == 10
    report = {
        "schema": "coupled-vector-320-target-d5-covariance-v1",
        "passed": True,
        "endpoint_source_states": list(STATES),
        "projected_target_keys_per_state": [len(columns[state]) for state in STATES],
        "five_simple_root_highest_checks": root_checks,
        "five_cartan_weight_checks": cartan_checks,
        "doubled_D5_highest_weight": [2, 2, 2, 0, 0],
        "target_vector_variance": "upper vector in orthonormal frame",
        "target_spinor_variance": "physical spinor action",
        "Fock_variance": "positive quadratic lift",
        "wrong_lower_vector_variance_detected": wrong_vector_variance_detected,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (
                ENDPOINT, FOCK_LIFT, EXTERNAL_ROOTS, cd.GAMMA,
                Path(endpoint.__file__), Path(external.__file__),
                Path(jet.__file__), Path(scalar.__file__),
                Path(fock.__file__), Path(cd.__file__), Path(__file__)
            )
        },
        "boundary": "Exact target D5 covariance on two coupled-constraint output columns. This fixes the index-variance convention but does not compute the complete 15-by-14 map or its augmented rank.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "receipt": str(OUT.relative_to(ROOT)),
        "sha256": sha(OUT),
        "root_checks": root_checks,
        "cartan_checks": cartan_checks,
    }))


if __name__ == "__main__":
    main()
