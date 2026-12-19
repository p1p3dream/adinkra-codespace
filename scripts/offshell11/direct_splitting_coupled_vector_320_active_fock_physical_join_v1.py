#!/usr/bin/env python3
"""Exact physical-unit join of all active Fock states on radical vacuum."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as unit
import p06_selector_split_to_unit_physical_adapter_audit as physical
import p06_grade24_h3_type768_highest_gate as spin
import vector_grade14_strict_source_b8_probe as native

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_active_fock_physical_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    assert sha(unit.GAMMA) == spin.GAMMA_SHA
    rotor = unit.load_h()
    identity = [(i, 1) for i in range(32)]
    checks = 0
    maximum_support = 0
    nonzero = 0
    for active in range(256):
        source = physical.physical_basis(active, 0, rotor)
        maximum_support = max(maximum_support, len(source))
        for generator in range(32):
            target, step = native.act_word(1 << generator, active << 8, identity)
            target_active, target_radical = target >> 8, target & 255
            expected = ({state: step * coefficient for state, coefficient in
                         physical.physical_basis(target_active, target_radical, rotor).items()}
                        if step else {})
            actual = unit.act(generator, source, rotor,
                              2 if generator % 16 < 8 else 1)
            assert actual == expected, (active, generator)
            nonzero += bool(actual)
            checks += 1
    assert checks == 8192 and nonzero > 0
    report = {
        "schema": "coupled-vector-320-active-fock-physical-join-v1",
        "passed": True,
        "radical_vacuum_active_states": 256,
        "formal_generator_checks": checks,
        "nonzero_actions": nonzero,
        "maximum_unit_basis_support": maximum_support,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (unit.GAMMA, Path(unit.__file__), Path(physical.__file__),
                          Path(native.__file__), Path(__file__))},
        "boundary": "Complete active-state, radical-vacuum state-action join to the pinned unit Cl32 Fock frame. It does not construct the physical 44+84|128 Spin9 Clebsch basis, couple external tensor variance, or extract the integral 496-by-393 operator.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "checks": checks, "nonzero": nonzero,
                      "maximum_support": maximum_support}))


if __name__ == "__main__":
    main()
