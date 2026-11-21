#!/usr/bin/env python3
"""Exact light-cone splitting of the external 11D spinor into two Spin9 copies."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as frame
import p06_grade24_h3_type768_highest_gate as physical

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_external_null_spinor_split_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    assert sha(physical.GAMMA) == physical.GAMMA_SHA
    g, _, transverse = frame.frame()
    a, b = g[1], g[6]
    identity = np.eye(32, dtype=np.int64)
    assert np.array_equal(a @ a, np.zeros_like(identity))
    assert np.array_equal(b @ b, np.zeros_like(identity))
    assert np.array_equal(a @ b + b @ a, identity)
    plus, minus = a @ b, b @ a
    assert np.array_equal(plus @ plus, plus)
    assert np.array_equal(minus @ minus, minus)
    assert np.array_equal(plus @ minus, np.zeros_like(identity))
    assert np.array_equal(plus + minus, identity)
    assert np.array_equal(plus, np.diag([1] * 16 + [0] * 16))
    assert np.array_equal(minus, np.diag([0] * 16 + [1] * 16))
    assert np.linalg.matrix_rank(a) == np.linalg.matrix_rank(b) == 16
    sign_checks = 0
    for h in transverse:
        assert not np.any(h[:16, 16:]) and not np.any(h[16:, :16])
        assert np.array_equal(h[:16, :16], -h[16:, 16:])
        assert np.array_equal(h @ a + a @ h, np.zeros((32, 32)))
        assert np.array_equal(h @ b + b @ h, np.zeros((32, 32)))
        sign_checks += 1
    rotation_checks = 0
    for i in range(9):
        for j in range(i + 1, 9):
            rotation = transverse[i] @ transverse[j]
            assert np.array_equal(rotation[:16, :16], rotation[16:, 16:])
            rotation_checks += 1
    mutated = plus.copy()
    mutated[0, 0] = 0
    assert not np.array_equal(mutated + minus, identity)
    report = {
        "schema": "coupled-vector-320-external-null-spinor-split-v1",
        "passed": True,
        "null_clifford_anticommutator": 1,
        "null_generator_ranks": [16, 16],
        "projector_ranks": [16, 16],
        "projector_coordinate_blocks": ["0..15", "16..31"],
        "transverse_opposite_gamma_block_checks": sign_checks,
        "identical_spin9_rotation_block_checks": rotation_checks,
        "projector_mutation_rejected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (physical.GAMMA, Path(frame.__file__), Path(__file__))},
        "boundary": "Exact external spinor 16+16 light-cone split in the pinned physical gamma frame. It does not yet map the two abstract target scalar rows to the full physical 320 tensor or bind the coupled D action and integral null lattice.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "projector_ranks": [16, 16], "rotation_checks": rotation_checks}))


if __name__ == "__main__":
    main()
