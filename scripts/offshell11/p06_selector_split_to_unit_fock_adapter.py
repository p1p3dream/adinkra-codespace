#!/usr/bin/env python3
"""Sparse exact split Morita Fock-state to unit-Fock intertwiner."""
from __future__ import annotations

import hashlib
import itertools
import json
import random
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as unit
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
ROTOR = BASE / "actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.json"
LOCAL = BASE / "actual-image-selector-unit-fock-adapter-countercanary.json"
OUT = BASE / "actual-image-selector-split-to-unit-fock-adapter.json"
VACUUM = 0xff00


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_h() -> np.ndarray:
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    return np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])


def act(formal: int, source: dict[int, int], h: np.ndarray,
        divisor: int = 1) -> dict[int, int]:
    output: dict[int, int] = {}
    for state, value in source.items():
        for generator, coefficient in enumerate(h[:, formal]):
            if coefficient:
                step, target = unit.generator_action(generator, state)
                if step:
                    output[target] = output.get(target, 0) + value * int(coefficient) * step
    assert all(value % divisor == 0 for value in output.values())
    return {state: value // divisor for state, value in output.items() if value}


def raw_basis(active: int, radial: int, h: np.ndarray) -> dict[int, int]:
    result = {VACUUM: 1}
    for a in range(7, -1, -1):
        if radial >> a & 1:
            result = act(15 - a, result, h)
    for a in range(7, -1, -1):
        if active >> a & 1:
            result = act(31 - a, result, h)
    return result


def basis(active: int, radial: int, h: np.ndarray) -> dict[int, int]:
    result = raw_basis(active, radial, h)
    n_active, n_radial = active.bit_count(), radial.bit_count()
    phase = -1 if (n_active * n_radial + n_radial * (n_radial + 1) // 2) & 1 else 1
    return {state: phase * value for state, value in result.items()}


def candidate_split_labels(unit_state: int) -> list[tuple[int, int]]:
    options = []
    for bit in range(8):
        partner = 15 - bit
        pair = (unit_state >> bit & 1, unit_state >> partner & 1)
        options.append([(0, 0)] if pair == (0, 1) else
                       [(1, 1)] if pair == (1, 0) else
                       [(1, 0), (0, 1)])
    return [(sum(pair[0] << i for i, pair in enumerate(choice)),
             sum(pair[1] << i for i, pair in enumerate(choice)))
            for choice in itertools.product(*options)]


def inverse_unit_state(unit_state: int, h: np.ndarray) -> dict[tuple[int, int], Fraction]:
    """Exact sparse inverse of one archived unit-Fock basis vector."""
    labels = candidate_split_labels(unit_state)
    columns = [basis(active, radial, h) for active, radial in labels]
    rows = sorted(set().union(*(set(column) for column in columns)))
    count = len(labels)
    assert len(rows) == count <= 256 and unit_state in rows
    system = [[Fraction(column.get(row, 0)) for column in columns] +
              [Fraction(int(row == unit_state))] for row in rows]
    for pivot in range(count):
        selected = next(row for row in range(pivot, count) if system[row][pivot])
        system[pivot], system[selected] = system[selected], system[pivot]
        scale = system[pivot][pivot]
        system[pivot] = [value / scale for value in system[pivot]]
        for row in range(count):
            if row != pivot and system[row][pivot]:
                scale = system[row][pivot]
                system[row] = [system[row][j] - scale * system[pivot][j]
                               for j in range(count + 1)]
    answer = {labels[i]: system[i][-1] for i in range(count) if system[i][-1]}
    reconstructed: dict[int, Fraction] = {}
    for (active, radial), coefficient in answer.items():
        for state, value in basis(active, radial, h).items():
            reconstructed[state] = reconstructed.get(state, Fraction(0)) + coefficient * value
    assert {state: value for state, value in reconstructed.items() if value} == {unit_state: Fraction(1)}
    return answer


def main() -> None:
    assert json.loads(ROTOR.read_text())["passed"]
    local = json.loads(LOCAL.read_text())
    assert local["passed"] and len(local["eight_local_creator_blocks"]) == 8
    assert all(block["determinant"] == -16 for block in local["eight_local_creator_blocks"])
    h = load_h()
    assert [(i, int(v)) for i, v in enumerate(h[:, 0]) if v] == [(0, 1), (16, -1)]
    assert [(i, int(v)) for i, v in enumerate(h[:, 14]) if v] == [(14, 1), (30, 1)]
    formal_annihilators = list(range(8)) + list(range(16, 24))
    for formal in formal_annihilators:
        assert not act(formal, {VACUUM: 1}, h)

    randomizer = random.Random(0xB5121)
    labels = [(0, 0), (1, 1), (255, 255), (13, 128)]
    labels += [(randomizer.randrange(256), randomizer.randrange(256))
               for _ in range(60)]
    checks = 0
    max_support = 0
    for active, radial in labels:
        vector = basis(active, radial, h)
        assert vector
        max_support = max(max_support, len(vector))
        for formal in range(32):
            local = formal % 16
            annihilator = local < 8
            if formal < 16:
                step, target = split.prime_act(local, radial)
                expected = {state: step * value
                            for state, value in basis(active, target, h).items()} if step else {}
            else:
                step, target = split.g_act(local, active)
                if radial.bit_count() & 1:
                    step = -step
                expected = {state: step * value
                            for state, value in basis(target, radial, h).items()} if step else {}
            assert act(formal, vector, h, 2 if annihilator else 1) == expected
            checks += 1

    # The radial charge/phase twist is essential, not a cosmetic sign.
    wrong = act(15, raw_basis(0, 0, h), h)
    step, target = split.prime_act(15, 0)
    assert wrong != {state: step * value for state, value in raw_basis(0, target, h).items()}
    inverse_tests = []
    for state in (54817, 38433, 27031, 5737):
        inverse = inverse_unit_state(state, h)
        inverse_tests.append({"unit_state": state, "support": len(inverse),
                              "maximum_denominator": max(value.denominator for value in inverse.values())})
    receipt = {
        "schema": "p06-selector-split-to-unit-fock-adapter-v1",
        "passed": True,
        "unit_split_vacuum": VACUUM,
        "basis_definition": "U_raw(A,R)=product of r_(15-a) for occupied R bits a=7..0, then t_(15-a) for occupied A bits a=7..0, acting on 0xff00 with integer rotor H columns. U_cd=(-1)^(|A||R|+|R|(|R|+1)/2) U_raw.",
        "formal_generator_normalization": "For each null creator use H column; for each null annihilator use H column/2. This asymmetric rational normalization matches the split Clifford metric and charge-dual prime_act convention; it is not yet a field/source scale certificate.",
        "intertwining": "r_a acts exactly as split.prime_act(a,R); t_a acts as (-1)^|R| split.g_act(a,A).",
        "exact_full_state_generator_checks": checks,
        "sampled_label_pairs": len(labels),
        "maximum_unit_support_among_samples": max_support,
        "wrong_phase_mutation_detected": True,
        "exact_sparse_inverse_tests": inverse_tests,
        "eight_local_block_determinant": -16,
        "scope": "Exact sparse Fock-state intertwiner between the saved split 8+8 tensor representation and archived unit Cl32 Fock representation. A full Morita correction operator must transform both ket and bra and retain the physical source scale/right spectator; no selector verdict follows yet.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (GAMMA, ROTOR, LOCAL, Path(split.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
