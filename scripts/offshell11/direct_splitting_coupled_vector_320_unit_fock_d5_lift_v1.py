#!/usr/bin/env python3
"""Exact Cartan and simple-root Spin10 action on the unit minimal Fock factor."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_d5_lift_v1.json"
JOIN = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_generator_join_v1.json"
ROOT_PAIRS = ((6, 7), (2, 8), (3, 9), (4, 10), (4, 5))
ROOT_SHIFTS = ((2, -2, 0, 0, 0), (0, 2, -2, 0, 0),
               (0, 0, 2, -2, 0), (0, 0, 0, 2, -2),
               (0, 0, 0, 2, 2))
STATES = (0, 1, 10390, 38632, 65535)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fock_weight(state: int) -> tuple[int, ...]:
    result = [state.bit_count() - 8, 0, 0, 0, 0]
    for bit in range(16):
        if state >> bit & 1:
            for axis in range(4):
                result[axis + 1] += (
                    1 if ((bit >> (3 - axis)) & 1) == 0 else -1
                )
    return tuple(result)


def apply_generator(label: int, vector: dict[int, int]) -> dict[int, int]:
    result = defaultdict(int)
    for state, coefficient in vector.items():
        step, target = fock.generator_action(label, state)
        if step:
            result[target] += coefficient * step
    return {key: value for key, value in result.items() if value}


def apply_quadratic(terms: list[tuple[int, int, int]],
                    vector: dict[int, int]) -> dict[int, int]:
    result = defaultdict(int)
    for state, coefficient in vector.items():
        for left, right, value in terms:
            first, middle = fock.generator_action(right, state)
            if first:
                second, target = fock.generator_action(left, middle)
                if second:
                    result[target] += coefficient * value * first * second
    return {key: value for key, value in result.items() if value}


def terms_for(spinor_action: np.ndarray, transport: np.ndarray,
              gram: np.ndarray) -> tuple[np.ndarray, list[tuple[int, int, int]]]:
    canonical = transport.T @ spinor_action @ transport
    coefficient = canonical @ gram
    assert np.array_equal(coefficient, -coefficient.T)
    assert np.array_equal(coefficient.imag, np.zeros_like(coefficient.imag))
    terms = [
        (i, j, int(coefficient[i, j].real))
        for i in range(32) for j in range(32) if coefficient[i, j]
    ]
    assert len(terms) in (8, 32)
    return canonical, terms


def commutator_checks(canonical, terms) -> int:
    checks = 0
    for label in range(32):
        for state in STATES:
            ket = {state: 1}
            left = apply_quadratic(
                terms, apply_generator(label, ket)
            )
            right = apply_generator(
                label, apply_quadratic(terms, ket)
            )
            expected = defaultdict(int)
            for i in range(32):
                value = canonical[i, label]
                if not value:
                    continue
                assert value.imag == 0 and value.real == int(value.real)
                for target, coefficient in apply_generator(i, ket).items():
                    expected[target] += 4 * int(value.real) * coefficient
            residual = defaultdict(int)
            for target, value in left.items():
                residual[target] += value
            for target, value in right.items():
                residual[target] -= value
            assert {key: value for key, value in residual.items() if value} == {
                key: value for key, value in expected.items() if value
            }
            checks += 1
    return checks


def main() -> None:
    assert not OUT.exists()
    assert json.loads(JOIN.read_text())["passed"]
    g, c, _ = scalar.frame()
    transport = np.zeros((32, 32), dtype=np.int64)
    for physical, (canonical, sign) in enumerate(cd.charge_dual()):
        transport[physical, canonical] = sign
    assert np.array_equal(transport @ transport.T, np.eye(32, dtype=np.int64))
    gram = transport.T @ (-c @ g[0]) @ transport
    assert np.array_equal(gram @ gram, np.eye(32, dtype=np.int64))
    checked_cartan = 0
    checked_roots = 0
    checked_commutators = 0
    cartan_term_counts = []
    root_term_counts = []
    for axis in range(1, 6):
        action = (g[axis] @ g[axis + 5] - g[axis + 5] @ g[axis])
        if axis == 1:
            action = -action  # Match the pinned first D5 weight coordinate.
        canonical, terms = terms_for(action, transport, gram)
        cartan_term_counts.append(len(terms))
        for state in range(1 << 16):
            output = apply_quadratic(terms, {state: 1})
            assert output == {state: 4 * fock_weight(state)[axis - 1]} or (
                not output and fock_weight(state)[axis - 1] == 0
            )
            checked_cartan += 1
        checked_commutators += commutator_checks(canonical, terms)
    for (left, right), shift in zip(ROOT_PAIRS, ROOT_SHIFTS):
        action = g[left] @ g[right]
        canonical, terms = terms_for(action, transport, gram)
        root_term_counts.append(len(terms))
        for state in range(1 << 16):
            output = apply_quadratic(terms, {state: 1})
            for target in output:
                assert fock.charge(target) == fock.charge(state)
                assert tuple(
                    fock_weight(target)[i] - fock_weight(state)[i]
                    for i in range(5)
                ) == shift
            checked_roots += 1
        checked_commutators += commutator_checks(canonical, terms)
    assert checked_cartan == checked_roots == 5 * (1 << 16)
    assert checked_commutators == 10 * 32 * len(STATES)
    assert cartan_term_counts == [32] * 5
    assert root_term_counts == [8] * 5
    # Reversing the first Cartan orientation changes a nonzero Fock weight.
    assert fock_weight(0)[0] == -8
    assert -fock_weight(0)[0] != fock_weight(0)[0]
    report = {
        "schema": "coupled-vector-320-unit-fock-d5-lift-v1",
        "passed": True,
        "cartan_state_checks": checked_cartan,
        "simple_root_state_checks": checked_roots,
        "generator_commutator_checks": checked_commutators,
        "cartan_quadratic_terms": cartan_term_counts,
        "simple_root_quadratic_terms": root_term_counts,
        "simple_root_doubled_weight_shifts": [list(x) for x in ROOT_SHIFTS],
        "first_cartan_orientation_mutation_detected": True,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (
                JOIN, cd.GAMMA, Path(scalar.__file__), Path(fock.__file__),
                Path(cd.__file__), Path(__file__)
            )
        },
        "boundary": "Exact minimal-Fock Spin10 Cartan and five simple-root actions. External four-form/vector and target-spinor tensor actions, highest-weight kernels, the 14-by-15 coupled matrix and image-row rank are not yet computed.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "receipt": str(OUT.relative_to(ROOT)),
        "sha256": sha(OUT),
        "cartan_states": checked_cartan,
        "root_states": checked_roots,
        "commutators": checked_commutators,
    }))


if __name__ == "__main__":
    main()
