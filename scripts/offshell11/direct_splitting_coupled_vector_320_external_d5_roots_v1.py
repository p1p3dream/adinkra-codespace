#!/usr/bin/env python3
"""Exact five Spin10 simple-root actions on vector and four-form source axes."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_external_d5_roots_v1.json"
FOCK_LIFT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_d5_lift_v1.json"
ROOT_PAIRS = ((6, 7), (2, 8), (3, 9), (4, 10), (4, 5))
ROOT_SHIFTS = ((2, -2, 0, 0, 0), (0, 2, -2, 0, 0),
               (0, 0, 2, -2, 0), (0, 0, 0, 2, -2),
               (0, 0, 0, 2, 2))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(axis: int) -> tuple[int, ...]:
    result = [0] * 5
    if axis:
        pair = (axis - 1) % 5
        sign = 1 if axis <= 5 else -1
        if pair == 0:
            sign = -sign  # Pinned Fock first-Cartan orientation.
        result[pair] = 2 * sign
    return tuple(result)


def form_weight(external: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(weight(axis)[i] for axis in external) for i in range(5))


def vector_root(spinor_action: np.ndarray,
                gamma: list[np.ndarray]) -> dict[int, tuple[int, int]]:
    result = {}
    for source, matrix in enumerate(gamma):
        commutator = spinor_action @ matrix - matrix @ spinor_action
        if not np.any(commutator):
            continue
        matches = [
            (target, coefficient)
            for target, candidate in enumerate(gamma)
            for coefficient in (-2, -1, 1, 2)
            if np.array_equal(commutator, coefficient * candidate)
        ]
        assert len(matches) == 1
        result[source] = matches[0]
    assert len(result) == 2
    return result


def raise_form(external: tuple[int, ...],
               vector: dict[int, tuple[int, int]]) -> dict[tuple[int, ...], int]:
    output = defaultdict(int)
    for position, source in enumerate(external):
        if source not in vector:
            continue
        target, coefficient = vector[source]
        changed = list(external)
        changed[position] = target
        if len(set(changed)) < 4:
            continue
        inversions = sum(
            changed[i] > changed[j]
            for i in range(4) for j in range(i + 1, 4)
        )
        key = tuple(sorted(changed))
        output[key] += -coefficient if inversions & 1 else coefficient
    return {key: value for key, value in output.items() if value}


def main() -> None:
    assert not OUT.exists()
    assert json.loads(FOCK_LIFT.read_text())["passed"]
    g, _, _ = scalar.frame()
    identity = np.eye(32, dtype=np.int64)
    for axis in range(1, 6):
        assert np.array_equal(
            g[axis] @ g[axis + 5] + g[axis + 5] @ g[axis], identity
        )
    all_forms = list(itertools.combinations(range(11), 4))
    assert len(all_forms) == 330
    root_records = []
    vector_checks = form_checks = nonzero_form_edges = 0
    for pair, shift in zip(ROOT_PAIRS, ROOT_SHIFTS):
        action = g[pair[0]] @ g[pair[1]]
        vector = vector_root(action, g)
        for source, (target, coefficient) in vector.items():
            assert tuple(
                weight(target)[i] - weight(source)[i] for i in range(5)
            ) == shift
            assert np.array_equal(
                action @ g[source] - g[source] @ action,
                coefficient * g[target]
            )
            vector_checks += 1
        edges = 0
        for external in all_forms:
            for target, value in raise_form(external, vector).items():
                assert value
                assert tuple(
                    form_weight(target)[i] - form_weight(external)[i]
                    for i in range(5)
                ) == shift
                edges += 1
                form_checks += 1
        nonzero_form_edges += edges
        root_records.append({
            "spinor_gamma_pair": list(pair),
            "doubled_weight_shift": list(shift),
            "vector_action": [
                [source, target, coefficient]
                for source, (target, coefficient) in sorted(vector.items())
            ],
            "nonzero_fourform_edges": edges,
        })
    assert vector_checks == 10 and form_checks == nonzero_form_edges
    assert nonzero_form_edges > 0
    # Reversing one root coefficient violates its exact gamma commutator.
    first = root_records[0]["vector_action"][0]
    source, target, coefficient = first
    action = g[ROOT_PAIRS[0][0]] @ g[ROOT_PAIRS[0][1]]
    assert not np.array_equal(
        action @ g[source] - g[source] @ action,
        -coefficient * g[target]
    )
    report = {
        "schema": "coupled-vector-320-external-d5-roots-v1",
        "passed": True,
        "vector_gamma_commutator_checks": vector_checks,
        "fourform_weight_shift_checks": form_checks,
        "nonzero_fourform_edges": nonzero_form_edges,
        "root_records": root_records,
        "wrong_root_coefficient_mutation_detected": True,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (FOCK_LIFT, Path(scalar.__file__), Path(__file__))
        },
        "boundary": "Exact exterior-axis D5 root action only. Source/target spinor variance and coupled-map covariance still require a join before highest-weight matrix entries are inferred.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "receipt": str(OUT.relative_to(ROOT)),
        "sha256": sha(OUT),
        "fourform_edges": nonzero_form_edges,
    }))


if __name__ == "__main__":
    main()
