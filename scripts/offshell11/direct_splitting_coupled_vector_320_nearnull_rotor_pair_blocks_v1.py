#!/usr/bin/env python3
"""Eight independent canonical generator-pair blocks of the near-null rotor."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
ROTOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_pair_blocks_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dense(triples):
    matrix = np.zeros((32, 32), dtype=np.int64)
    for i, j, value in triples:
        matrix[i, j] = value
    return matrix


def main():
    assert not OUT.exists()
    rotor = json.loads(ROTOR.read_text())
    assert rotor["passed"]
    g, c, _ = scalar.frame()
    transport = np.zeros((32, 32), dtype=np.int64)
    for physical, (canonical, sign) in enumerate(cd.charge_dual()):
        transport[physical, canonical] = sign
    assert np.array_equal(transport.T @ transport,
                          np.eye(32, dtype=np.int64))
    source = [transport.T @ dense(triples) @ transport
              for triples in rotor["spin_coefficients_sparse"]]
    blocks = []
    block_index = {}
    for block, i in enumerate(range(8)):
        j = 15 - i
        indices = [i, j, 31 - i, 31 - j]
        for index in indices:
            assert index not in block_index
            block_index[index] = block
        pieces = [matrix[np.ix_(indices, indices)]
                  for matrix in source]
        assert sum(int(np.count_nonzero(piece)) for piece in pieces) == 8
        blocks.append({
            "annihilator_bits": [i, j],
            "canonical_generator_indices": indices,
            "constant_block": pieces[0].tolist(),
            "linear_block": pieces[1].tolist(),
        })
    assert len(block_index) == 32
    assert all(block_index[i] == block_index[j]
               for matrix in source for i, j in zip(*np.nonzero(matrix)))
    assert sum(int(np.count_nonzero(matrix)) for matrix in source) == 64
    unit_gram = transport.T @ (-2 * c @ g[0]) @ transport
    metric_checks = 0
    for t in (1, 2, 3):
        transformed = source[0] + t * source[1]
        momentum_gram = transport.T @ (-2 * c @ (g[1] + t * t * g[6])) @ transport
        assert np.array_equal(transformed.T @ momentum_gram @ transformed,
                              2 * t * t * unit_gram)
        metric_checks += 32 * 32
    # Mixing creators across an unrelated pair must violate locality.
    mutant = source[0].copy()
    mutant[0, 17] += 1
    assert block_index[0] != block_index[17]
    assert any(block_index[i] != block_index[j]
               for i, j in zip(*np.nonzero(mutant)))
    result = {
        "schema": "coupled-vector-320-nearnull-rotor-pair-blocks-v1",
        "passed": True,
        "canonical_generator_pair_blocks": 8,
        "generator_indices_per_block": 4,
        "spin_polynomial_nonzero_entries": 64,
        "blocks": blocks,
        "full_metric_cells_checked": metric_checks,
        "cross_block_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ROTOR, cd.GAMMA, cd.SCREEN,
                                      Path(cd.__file__), Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "Exact 32-generator rotor block factorization. An induced Fock operator is not constructed; fermionic parity signs and the near-null DVR lattice remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "blocks": 8,
                      "metric_cells": metric_checks}))


if __name__ == "__main__":
    main()
