#!/usr/bin/env python3
"""One exact four-form source column through projected 320, L330 and full Fhat."""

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
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_column_join_v1.json"
GENERATOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_generator_join_v1.json"
FILTER = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json"
EXTERNAL = (1, 3, 5, 7)
INPUT_STATE = 38632


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def apply_d(label: int, state: int, transport: list[tuple[int, int]]) -> tuple[int, int]:
    canonical, sign = transport[label]
    coefficient, target = fock.generator_action(canonical, state)
    return sign * coefficient, target


def scalar_action(b: np.ndarray, state: int,
                  transport: list[tuple[int, int]]) -> dict[int, int]:
    result: dict[int, int] = defaultdict(int)
    for a in range(32):
        for beta in range(a + 1, 32):
            value = int(b[a, beta])
            if not value:
                continue
            inner, middle = apply_d(beta, state, transport)
            if inner:
                outer, target = apply_d(a, middle, transport)
                result[target] += value * inner * outer
    return {state: value for state, value in result.items() if value}


def divergence_action(b: np.ndarray, state: int,
                      transport: list[tuple[int, int]]) -> dict[int, int]:
    result: dict[int, int] = defaultdict(int)
    for a in range(32):
        for beta in range(32):
            value = int(b[a, beta])
            if not value:
                continue
            inner, middle = apply_d(beta, state, transport)
            if inner:
                outer, target = apply_d(a, middle, transport)
                result[target] += value * inner * outer
    return {state: value for state, value in result.items() if value}


def full_image(source: dict[int, int], pbw) -> tuple[dict[int, int], dict[int, int]]:
    states, starts, sizes, offsets, matrix = pbw
    inverse = {state: index for index, state in enumerate(states)}
    numerator: dict[int, int] = defaultdict(int)
    actual: dict[int, int] = defaultdict(int)
    e6 = 87178291200
    for state, coefficient in source.items():
        index = inverse[state]
        first, size = starts[index], sizes[index]
        local = index - first
        for row in range(first, first + size):
            target = states[row]
            raw = matrix[offsets[row] + local]
            assert raw % 256 == 0
            value = raw // 256 + (660 if row == index else 0)
            if value:
                numerator[target] += coefficient * value
                if abs(fock.charge(target)) == 6:
                    actual[target] += coefficient * e6 * value
    return ({state: value for state, value in numerator.items() if value},
            {state: value for state, value in actual.items() if value})


def main() -> None:
    assert not OUT.exists()
    assert json.loads(GENERATOR.read_text())["passed"]
    assert json.loads(FILTER.read_text())["passed"]
    g, c, _ = scalar.frame()
    gamma = [g[0]]
    metric = [1]
    for axis in range(1, 6):
        gamma.extend((g[axis] + g[axis + 5], g[axis] - g[axis + 5]))
        metric.extend((1, -1))
    assert len(gamma) == len(metric) == 11
    identity = np.eye(32, dtype=np.int64)
    for a in range(11):
        for beta in range(11):
            expected = 2 * metric[a] * identity if a == beta else np.zeros_like(identity)
            assert np.array_equal(gamma[a] @ gamma[beta] + gamma[beta] @ gamma[a],
                                  expected)
    dual = [c @ x @ (-c) for x in gamma]
    b, unprojected = jet.matrices(gamma, c, metric, EXTERNAL)
    assert np.array_equal(b.T, -b) and np.count_nonzero(b) == 32
    projected, _ = jet.project(unprojected, dual, metric)
    trace = sum((metric[a] * dual[a] @ projected[a] for a in range(11)),
                np.zeros((32, 32), dtype=complex))
    assert np.count_nonzero(trace) == 0
    transport = cd.charge_dual()
    source_states = (0, 1, 10390, INPUT_STATE, 65535)
    for state in source_states:
        left = divergence_action(b, state, transport)
        right = {target: 2 * value for target, value in
                 scalar_action(b, state, transport).items()}
        assert left == right
    scalar_column = scalar_action(b, INPUT_STATE, transport)
    assert scalar_column == {38440: -4, 38635: -1}
    target_320: dict[tuple[int, int, int], int] = defaultdict(int)
    for axis in range(11):
        for alpha in range(32):
            for beta in range(32):
                coefficient = projected[axis][alpha, beta]
                if not coefficient:
                    continue
                assert coefficient.imag == 0 and coefficient.real == int(coefficient.real)
                value, target = apply_d(beta, INPUT_STATE, transport)
                if value:
                    target_320[axis, alpha, target] += int(coefficient.real) * value
    target_320 = {key: value for key, value in target_320.items() if value}
    assert target_320
    numerator, image = full_image(scalar_column, fock.load_pbw())
    assert len(image) == 4 and image[27010] == 2640 * 87178291200
    # A separate off-charge ket detects removal of the full polynomial filter.
    wrong_numerator, filtered_control = full_image({32771: 1}, fock.load_pbw())
    assert wrong_numerator == {32771: 660} and filtered_control == {}
    report = {
        "schema": "coupled-vector-320-unit-column-join-v1",
        "passed": True,
        "momentum": "p=e0",
        "external_fourform_axes_in_orthonormal_frame": list(EXTERNAL),
        "input_unit_fock_state": INPUT_STATE,
        "input_charge": fock.charge(INPUT_STATE),
        "cartesian_gamma_clifford_pair_checks": 11 * 11,
        "projected_320_gamma_trace_zero": True,
        "projected_320_output_keys": len(target_320),
        "unprojected_divergence_equals_two_L330_states": list(source_states),
        "L330_output": [[state, value] for state, value in sorted(scalar_column.items())],
        "unfiltered_numerator_output_keys": len(numerator),
        "full_Fhat_output": [[state, value] for state, value in sorted(image.items())],
        "off_charge_unfiltered_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (GENERATOR, FILTER, cd.GAMMA, fock.PBW,
                                      Path(jet.__file__), Path(scalar.__file__),
                                      Path(cd.__file__), Path(fock.__file__),
                                      Path(__file__))},
        "boundary": "One unconstrained four-form source column at p=e0, with vector source zero. Not a C_mix kernel column, generic scalar-image theorem, near-null Smith lattice, or off-shell result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "projected_keys": len(target_320), "full_image_keys": len(image)}))


if __name__ == "__main__":
    main()
