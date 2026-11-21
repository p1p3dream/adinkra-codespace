#!/usr/bin/env python3
"""Show why unrotated eight-bit correction rows are not unit-Fock rows."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as unit
import p06_grade24_h3_right_q_type768_probe as gate
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
ROTOR = BASE / "actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.json"
RAW22 = BASE / "actual-image-curvature-fourform-grade22-h1-full-n1-row-exclusion.json"
OUT = BASE / "actual-image-selector-unit-fock-adapter-countercanary.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert json.loads(ROTOR.read_text())["passed"]
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    assert [(j, int(c)) for j, c in enumerate(h[:, 0]) if c] == [(0, 1), (16, -1)]
    assert [(j, int(c)) for j, c in enumerate(h[:, 14]) if c] == [(14, 1), (30, 1)]
    assert split.prime_act(0, 0) == (0, 0)
    assert unit.generator_action(16, 0) == (1, 32768)
    split_vacuum = 0xff00
    for formal in list(range(8)) + list(range(16, 24)):
        acted: dict[int, int] = {}
        for generator, coefficient in enumerate(h[:, formal]):
            if coefficient:
                step, target = unit.generator_action(generator, split_vacuum)
                if step:
                    acted[target] = acted.get(target, 0) + int(coefficient) * step
        assert not any(acted.values())

    def formal_action(formal: int, source: dict[int, int]) -> dict[int, int]:
        output: dict[int, int] = {}
        for state, value in source.items():
            for generator, coefficient in enumerate(h[:, formal]):
                if coefficient:
                    step, target = unit.generator_action(generator, state)
                    if step:
                        output[target] = output.get(target, 0) + value * int(coefficient) * step
        return {state: value for state, value in output.items() if value}

    def determinant4(matrix: list[list[int]]) -> int:
        total = 0
        for perm in itertools.permutations(range(4)):
            inversions = sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
            product = 1
            for row in range(4):
                product *= matrix[row][perm[row]]
            total += -product if inversions & 1 else product
        return total

    local_blocks = []
    for a in range(8):
        j = 15 - a
        r, t = j, 16 + j
        columns = [{split_vacuum: 1}, formal_action(r, {split_vacuum: 1}),
                   formal_action(t, {split_vacuum: 1}),
                   formal_action(t, formal_action(r, {split_vacuum: 1}))]
        states = [split_vacuum & ~(1 << j), split_vacuum,
                  split_vacuum | (1 << a),
                  (split_vacuum & ~(1 << j)) | (1 << a)]
        matrix = [[column.get(state, 0) for column in columns] for state in states]
        assert all(set(column).issubset(set(states)) for column in columns)
        assert determinant4(matrix) == -16
        local_blocks.append({"pair": [a, j], "formal_creators": [r, t],
                             "unit_states": states, "matrix": matrix,
                             "determinant": -16})

    pbw = unit.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    checks = []
    for source, output, expected_source, expected_f in (
        (54817, 26898, {38433: 2, 54819: -1}, -1320),
        (27031, 5739, {10647: -2}, -1320),
    ):
        acted: dict[int, int] = {}
        for generator, coefficient in enumerate(h[:, 14]):
            if not coefficient:
                continue
            step, target = unit.generator_action(generator, source)
            if step:
                acted[target] = acted.get(target, 0) + int(coefficient) * step
        acted = {state: value for state, value in acted.items() if value}
        assert acted == expected_source
        image, _ = gate.left_f_after_t(acted, pbw, inverse)
        assert image.get(output, 0) == expected_f
        checks.append({"input": source, "output": output,
                       "rotated_r14_source": sorted(acted.items()),
                       "fhat_coefficient": expected_f})

    raw = json.loads(RAW22.read_text())
    assert not raw["passed"] and not raw["valid_selector_inference"]
    receipt = {
        "schema": "p06-selector-unit-fock-adapter-countercanary-v1",
        "passed": True,
        "scope": "Counterexample to direct identification of split eight-bit states and raw formal Clifford generators with archived unit-Fock labels. The split prime_act includes a radial parity twist, so r14 is not yet a certified Morita N1 correction operator. No transported full-N1 row, C_sigma membership, or selector cancellation is inferred.",
        "rotor_columns": {"r0": [[0, 1], [16, -1]],
                          "r14": [[14, 1], [30, 1]]},
        "vacuum_mismatch": {"split_prime_r0": [0, 0],
                            "unit_g16": [1, 32768]},
        "correct_split_vacuum_in_unit_basis": 65280,
        "formal_annihilators_checked_on_split_vacuum": 16,
        "split_vacuum_uniqueness": "For each a=0..7, r_a and t_a span unit g_a and g_(16+a); their simultaneous kernel forces lower bit a empty and upper bit 15-a occupied. Thus the common vacuum is uniquely 0xff00.",
        "eight_local_creator_blocks": local_blocks,
        "full_basis_invertibility": "Each disjoint two-mode creator block has exact determinant -16. Products across the eight pairs differ only by fermionic reordering signs, so the 65536-dimensional split creator basis is an exact invertible sparse basis over Q. This is not yet a completed Morita correction operator adapter.",
        "corrected_r14_rows": checks,
        "normalization": "Integer rotor numerator H; common factor sqrt(2) omitted. Nonzero status is invariant under that factor.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (GAMMA, ROTOR, unit.PBW, RAW22)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
