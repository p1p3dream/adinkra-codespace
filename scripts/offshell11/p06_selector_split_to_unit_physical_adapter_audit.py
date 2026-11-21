#!/usr/bin/env python3
"""Verify the native split constraint basis against the unit Fock basis."""
from __future__ import annotations

import hashlib
import json
import random
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as old
import vector_grade14_strict_source_b8_probe as native

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-selector-split-to-unit-physical-adapter-audit.json"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def physical_basis(active: int, radical: int, rotor) -> dict[int, int]:
    raw = old.raw_basis(active, radical, rotor)
    count = radical.bit_count()
    phase = -1 if (count * (count + 1) // 2) & 1 else 1
    return {state: phase * value for state, value in raw.items()}


def main() -> None:
    rotor = old.load_h()
    rng = random.Random(0xD546)
    samples = [(0, 0), (1, 1), (255, 255), (13, 128)]
    samples += [(rng.randrange(256), rng.randrange(256)) for _ in range(60)]
    identity = [(i, 1) for i in range(32)]
    checks = 0
    old_mismatch = None
    for active, radical in samples:
        source = physical_basis(active, radical, rotor)
        for generator in range(32):
            target, step = native.act_word(1 << generator,
                                           (active << 8) | radical, identity)
            next_active, next_radical = target >> 8, target & 255
            expected = ({state: step * value for state, value in
                         physical_basis(next_active, next_radical, rotor).items()}
                        if step else {})
            actual = old.act(generator, source, rotor,
                             2 if generator % 16 < 8 else 1)
            assert actual == expected, (active, radical, generator)
            checks += 1
            if old_mismatch is None:
                old_source = old.basis(active, radical, rotor)
                old_target = old.act(generator, old_source, rotor,
                                     2 if generator % 16 < 8 else 1)
                old_expected = ({state: step * value for state, value in
                                 old.basis(next_active, next_radical, rotor).items()}
                                if step else {})
                if old_target != old_expected:
                    old_mismatch = [active, radical, generator]
    assert old_mismatch is not None
    receipt = {
        "schema": "p06-selector-split-to-unit-physical-adapter-audit-v1",
        "passed": True,
        "native_split_action": "b8.act_word on formal labels, identity charge-dual map: radical (-1)^|active| prime_act, active g_act",
        "physical_unit_basis": "U_phys(A,R)=(-1)^(|R|(|R|+1)/2) U_raw(A,R)",
        "former_basis": "U_cd=(-1)^(|A||R|) U_phys; it intertwines a different tensor convention and is not native C_sigma coordinates",
        "sampled_label_pairs": len(samples),
        "exact_generator_checks": checks,
        "former_basis_first_native_mismatch": old_mismatch,
        "scope": "Native split-to-unit state adapter only. Correction-operator bra, source membership and selector image require separate joins. Prior U_cd-based Fhat correction receipts are not physical certificates.",
        "input_sha256": {str(path.relative_to(ROOT)): digest(path) for path in
                         (Path(old.__file__), Path(native.__file__), old.GAMMA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(digest(OUT))


if __name__ == "__main__":
    main()
