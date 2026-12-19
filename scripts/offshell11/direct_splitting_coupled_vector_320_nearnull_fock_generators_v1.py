#!/usr/bin/env python3
"""Literal polynomial near-null Clifford generator family on the unit Fock module."""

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
ROTOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_v1.json"
PAIR_BLOCKS = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_pair_blocks_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_fock_generators_v1.json"
STATES = (0, 1, 0x00ff, 0x55aa, 0xffff)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dense(triples):
    matrix = np.zeros((32, 32), dtype=np.int64)
    for i, j, value in triples:
        matrix[i, j] = value
    return matrix


def action(label, state, matrix):
    out = defaultdict(int)
    for generator in np.flatnonzero(matrix[label]):
        coefficient, target = fock.generator_action(int(generator), state)
        if coefficient:
            out[target] += int(matrix[label, generator]) * coefficient
    return {key: value for key, value in out.items() if value}


def anticommutator(a, b, state, matrix):
    out = defaultdict(int)
    for first, second in ((a, b), (b, a)):
        for middle, c1 in action(second, state, matrix).items():
            for target, c2 in action(first, middle, matrix).items():
                out[target] += c1 * c2
    return {key: value for key, value in out.items() if value}


def main():
    assert not OUT.exists()
    assert json.loads(PAIR_BLOCKS.read_text())["passed"]
    rotor = json.loads(ROTOR.read_text())
    assert rotor["passed"]
    g, c, _ = scalar.frame()
    transport = np.zeros((32, 32), dtype=np.int64)
    for physical, (canonical, sign) in enumerate(cd.charge_dual()):
        transport[physical, canonical] = sign
    inverse_num = [transport.T @ dense(triples) @ transport
                   for triples in rotor["inverse_numerator_coefficients_sparse"]]
    generator_coefficients = [matrix.T for matrix in inverse_num]
    unit_gram = transport.T @ (-2 * c @ g[0]) @ transport
    expected = [transport.T @ (-4 * c @ g[1]) @ transport,
                np.zeros((32, 32), dtype=np.int64),
                transport.T @ (-4 * c @ g[6]) @ transport]
    actual = [generator_coefficients[0] @ unit_gram @
              generator_coefficients[0].T,
              generator_coefficients[0] @ unit_gram @
              generator_coefficients[1].T +
              generator_coefficients[1] @ unit_gram @
              generator_coefficients[0].T,
              generator_coefficients[1] @ unit_gram @
              generator_coefficients[1].T]
    assert all(np.array_equal(a, b) for a, b in zip(actual, expected))
    checked = 0
    row_supports = []
    for t in (0, 1, 2):
        matrix = generator_coefficients[0] + t * generator_coefficients[1]
        row_supports.append(sorted(set(int(x) for x in
                                       np.count_nonzero(matrix, axis=1))))
        gram = expected[0] + t * t * expected[2]
        for state in STATES:
            for a in range(32):
                for b in range(32):
                    target = {state: int(gram[a, b])} if gram[a, b] else {}
                    assert anticommutator(a, b, state, matrix) == target
                    checked += 1
    mutant = generator_coefficients[0].copy()
    mutant[0, 0] += 1
    assert not np.array_equal(mutant @ unit_gram @ mutant.T, expected[0])
    result = {
        "schema": "coupled-vector-320-nearnull-fock-generators-v1",
        "passed": True,
        "formal_parameter": "s=t^2",
        "doubled_generator_definition": "Dtilde_p=N(t)^T D_unit with N(t)=2t S(t)^-1",
        "normalization": "{Dtilde_p,Dtilde_p}=2*(-2 C Gamma(p)); D_p=Dtilde_p/sqrt(2)",
        "coefficientwise_gram_powers": [0, 1, 2],
        "generator_row_supports_by_t": row_supports,
        "literal_anticommutator_checks": checked,
        "sample_states": list(STATES),
        "wrong_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ROTOR, PAIR_BLOCKS, cd.GAMMA,
                                      fock.PBW, Path(fock.__file__),
                                      Path(cd.__file__), Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "Exact near-null generator representation on one minimal Fock factor. It is not the full integral regular superfield, second-quantized source transport, Fhat(s) image, or null Smith lattice.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "checks": checked,
                      "row_supports": row_supports}))


if __name__ == "__main__":
    main()
