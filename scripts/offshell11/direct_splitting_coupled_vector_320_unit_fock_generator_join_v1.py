#!/usr/bin/env python3
"""Exact physical-spinor to unit-Fock Clifford generator convention join."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_generator_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def transported_action(label: int, state: int, transport: list[tuple[int, int]]) -> tuple[int, int]:
    canonical, sign = transport[label]
    value, target = fock.generator_action(canonical, state)
    return sign * value, target


def anticommutator(a: int, b: int, state: int,
                   transport: list[tuple[int, int]]) -> dict[int, int]:
    result: dict[int, int] = {}
    for first, second in ((a, b), (b, a)):
        coefficient, middle = transported_action(second, state, transport)
        if coefficient:
            step, target = transported_action(first, middle, transport)
            if step:
                result[target] = result.get(target, 0) + coefficient * step
    return {target: value for target, value in result.items() if value}


def main() -> None:
    assert not OUT.exists()
    gamma, c, _ = scalar.frame()
    transport = cd.charge_dual()
    assert len(transport) == 32 and len(set(i for i, _ in transport)) == 32
    gram = np.zeros((32, 32), dtype=np.int64)
    for a, (x, sx) in enumerate(transport):
        for b, (y, sy) in enumerate(transport):
            if x + y == 31:
                gram[a, b] = 2 * sx * sy * fock.metric(min(x, y))
    physical = -2 * c @ gamma[0]
    assert np.array_equal(gram, physical)
    assert np.array_equal(gram, gram.T)
    assert np.linalg.matrix_rank(gram.astype(float)) == 32
    states = (0, 1, 0x00ff, 0x55aa, 0xffff)
    checked = 0
    for state in states:
        for a in range(32):
            for b in range(32):
                expected = {state: int(gram[a, b])} if gram[a, b] else {}
                assert anticommutator(a, b, state, transport) == expected
                checked += 1
    changed = gram.copy()
    changed[0, 31] += 1
    assert not np.array_equal(changed, physical)
    report = {
        "schema": "coupled-vector-320-unit-fock-generator-join-v1",
        "passed": True,
        "physical_momentum": "p=e0",
        "physical_clifford_form": "{D_a,D_b}=-2(C Gamma_0)_{ab}",
        "charge_dual_transport": "signed permutation T=C(Gamma_1+Gamma_6)",
        "complete_generator_pair_metric_checks": 32 * 32,
        "literal_fock_anticommutator_checks": checked,
        "test_states": list(states),
        "metric_rank": 32,
        "changed_metric_entry_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (cd.GAMMA, Path(cd.__file__), Path(fock.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Exact Clifford generator convention at p=e0. This is not a T330/L330 source-column composition, a C_mix kernel calculation, or a null-DVR image.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "literal_checks": checked}))


if __name__ == "__main__":
    main()
