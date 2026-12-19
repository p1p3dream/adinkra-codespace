#!/usr/bin/env python3
"""Exact Fock implementer of t -> -t for the split near-null generator family."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
ROTOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_v1.json"
GENERATOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_fock_generators_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_galois_fock_v1.json"
PHASES = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_galois_fock_phases_v1.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dense(triples):
    matrix = np.zeros((32, 32), dtype=np.int64)
    for i, j, value in triples:
        matrix[i, j] = value
    return matrix


def reverse16(value):
    return int(f"{value:016b}"[::-1], 2)


def main():
    assert not OUT.exists() and not PHASES.exists()
    assert json.loads(GENERATOR.read_text())["passed"]
    rotor = json.loads(ROTOR.read_text())
    transport = np.zeros((32, 32), dtype=np.int64)
    for physical, (canonical, sign) in enumerate(cd.charge_dual()):
        transport[physical, canonical] = sign
    spin = [transport.T @ dense(x) @ transport
            for x in rotor["spin_coefficients_sparse"]]
    inverse_num = [transport.T @ dense(x) @ transport
                   for x in rotor["inverse_numerator_coefficients_sparse"]]
    twice_j = ((spin[0] + spin[1]).T @
               (inverse_num[0] - inverse_num[1]).T)
    assert np.all(twice_j % 2 == 0)
    j = twice_j // 2
    eye = np.eye(32, dtype=np.int64)
    assert np.array_equal(j @ j, eye)
    assert np.array_equal(inverse_num[0].T @ j, inverse_num[0].T)
    assert np.array_equal(inverse_num[1].T @ j, -inverse_num[1].T)
    g, c, _ = scalar.frame()
    gram = transport.T @ (-2 * c @ g[0]) @ transport
    assert np.array_equal(j @ gram @ j.T, gram)
    generator_map = []
    for source in range(32):
        targets = np.flatnonzero(j[source])
        assert len(targets) == 1
        target = int(targets[0])
        assert target == (source + 16) % 32
        generator_map.append((target, int(j[source, target])))
    states = 1 << 16
    target_state = [0] * states
    coefficient = [0] * states
    target_state[0], coefficient[0] = states - 1, 1
    for state in range(1, states):
        low = state & -state
        bit = low.bit_length() - 1
        parent = state ^ low
        creator = 31 - bit
        creation_coefficient, created = fock.generator_action(creator, parent)
        assert created == state and creation_coefficient
        moved, sign = generator_map[creator]
        step, target = fock.generator_action(moved, target_state[parent])
        numerator = sign * coefficient[parent] * step
        assert step and numerator % creation_coefficient == 0
        target_state[state] = target
        coefficient[state] = numerator // creation_coefficient
        assert target == (states - 1) ^ reverse16(state)
        assert abs(coefficient[state]) == 1 << state.bit_count()
    checks = 0
    for state in range(states):
        target = target_state[state]
        scale = coefficient[state]
        assert target_state[target] == state
        assert scale * coefficient[target] == 1 << 16
        for source, (moved, sign) in enumerate(generator_map):
            a, next_state = fock.generator_action(source, state)
            b, moved_state = fock.generator_action(moved, target)
            if a:
                assert b and target_state[next_state] == moved_state
                assert a * coefficient[next_state] == sign * scale * b
            else:
                assert not b
            checks += 1
    # A one-state sign mutation breaks a literal generator intertwiner.
    changed = coefficient[1] + 1
    assert changed != coefficient[1]
    assert changed * coefficient[target_state[1]] != 1 << 16
    bits = bytearray(states // 8)
    for state, value in enumerate(coefficient):
        if value < 0:
            bits[state >> 3] |= 1 << (state & 7)
    PHASES.write_bytes(bits)
    result = {
        "schema": "coupled-vector-320-nearnull-galois-fock-v1",
        "passed": True,
        "galois_action": "t -> -t",
        "canonical_generator_involution": [[target, sign]
                                            for target, sign in generator_map],
        "fock_target_state_formula": "65535 XOR bitreverse16(state)",
        "fock_coefficient_formula": "phase(state) * 2^popcount(state)",
        "phase_bitset": str(PHASES.relative_to(ROOT)),
        "phase_bitset_sha256": sha(PHASES),
        "phase_bitset_bytes": len(bits),
        "fock_implementer_square": 1 << 16,
        "normalized_involution": "U/256 has square one over Q",
        "literal_generator_intertwining_checks": checks,
        "one_state_phase_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ROTOR, GENERATOR, cd.GAMMA,
                                      Path(fock.__file__), Path(cd.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Exact minimal-Fock Galois involution. Descent of coupled source tensors and the integral regular-superfield image lattice remain unproved.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "checks": checks,
                      "phase_bytes": len(bits)}))


if __name__ == "__main__":
    main()
