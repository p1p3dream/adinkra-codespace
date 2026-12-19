#!/usr/bin/env python3
"""Bind physical 32 derivative labels to active/radical split on radical vacuum."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_selector_split_to_unit_fock_adapter as unit
import p06_selector_split_to_unit_physical_adapter_audit as physical
import p06_grade24_h3_type768_highest_gate as gamma
import vector_grade14_strict_source_b8_probe as native

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ACTIVE = BASE / "coupled_vector_320_active_derivative_84_to_128_v1.json"
OUT = BASE / "coupled_vector_320_physical_derivative_n0_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    assert sha(unit.GAMMA) == gamma.GAMMA_SHA
    assert json.loads(ACTIVE.read_text())["passed"]
    rotor = unit.load_h()
    inverse_twice = np.rint(2 * np.linalg.inv(rotor)).astype(np.int64)
    assert np.array_equal(rotor @ inverse_twice, 2 * np.eye(32))
    assert np.array_equal(inverse_twice @ rotor, 2 * np.eye(32))
    mapping = []
    for beta in range(32):
        entries = [(j, int(inverse_twice[j, beta]), 2 if j % 16 < 8 else 1)
                   for j in range(32) if inverse_twice[j, beta]]
        assert len(entries) == 2
        mapping.append(entries)
    identity = [(i, 1) for i in range(32)]
    checks = 0
    for active in range(256):
        source = physical.physical_basis(active, 0, rotor)
        for beta in range(32):
            direct = {}
            for state, value in source.items():
                step, target = unit.unit.generator_action(beta, state)
                if step:
                    direct[target] = direct.get(target, 0) + 2 * value * step
            direct = {state: value for state, value in direct.items() if value}
            expected = {}
            for formal, coefficient, divisor in mapping[beta]:
                target, step = native.act_word(1 << formal, active << 8, identity)
                if not step:
                    continue
                for state, value in physical.physical_basis(target >> 8, target & 255,
                                                             rotor).items():
                    expected[state] = expected.get(state, 0) + coefficient * divisor * step * value
            expected = {state: value for state, value in expected.items() if value}
            assert direct == expected, (active, beta)
            checks += 1
    active_mapping = [[j, coefficient * divisor]
                      for entries in mapping for j, coefficient, divisor in entries if j >= 16]
    assert len(active_mapping) == 32
    report = {
        "schema": "coupled-vector-320-physical-derivative-n0-join-v1",
        "passed": True,
        "physical_derivative_labels": 32,
        "full_unit_fock_state_action_checks": checks,
        "twice_inverse_rotor_sparse_mapping": mapping,
        "twice_physical_D_active_formal_mapping": active_mapping,
        "radical_vacuum_n0_rule": "Only formal labels 16..31 preserve radical PBW degree zero; their coefficient in 2 D_beta is the listed signed normalization. Formal labels 0..15 annihilate or raise radical degree.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (unit.GAMMA, ACTIVE, Path(unit.__file__),
                          Path(physical.__file__), Path(native.__file__), Path(__file__))},
        "boundary": "Exact physical-spinor derivative to split-generator state-action join on all 256 active states at radical vacuum. The archived physical 84-to-128 active matrix composes with this table to give the n0 derivative block. External 320 projection and coupled 2-by-2 entries are not yet evaluated.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "checks": checks}))


if __name__ == "__main__":
    main()
