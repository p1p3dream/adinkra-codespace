#!/usr/bin/env python3
"""Independent native B8 and q2 transport into the archived unit Fock basis."""
from __future__ import annotations

import hashlib
import json
import random
from collections import defaultdict
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as old
import vector_grade14_strict_source_b8_probe as b8
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-split-to-unit-physical-adapter-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def basis(active: int, radical: int, h):
    phase = -1 if (active.bit_count() * radical.bit_count()) & 1 else 1
    return {state: phase * value
            for state, value in old.basis(active, radical, h).items()}


def unit_charge(state: int) -> int:
    return -sum((-1 if index.bit_count() & 1 else 1)
                for index in range(16) if state >> index & 1)


def transport(source, h):
    out = defaultdict(int)
    for packed, value in source.items():
        for state, factor in basis(packed >> 8, packed & 255, h).items():
            out[state] += value * factor
    return {state: value for state, value in out.items() if value}


def main() -> None:
    h = old.load_h()
    charge_dual = split.charge_dual()
    rng = random.Random(0xB512F)
    samples = [(0, 0), (1, 0), (0, 1), (1, 1), (23, 33),
               (150, 105), (232, 15), (255, 255)]
    samples += [(rng.randrange(256), rng.randrange(256)) for _ in range(56)]
    formal_checks = native_word_checks = charge_checks = 0
    for active, radical in samples:
        source = basis(active, radical, h)
        for formal in range(32):
            label = formal % 16
            if formal < 16:
                step, new_radical = split.prime_act(label, radical)
                if active.bit_count() & 1:
                    step = -step
                expected = ({state: step * value for state, value in
                             basis(active, new_radical, h).items()} if step else {})
            else:
                step, new_active = split.g_act(label, active)
                expected = ({state: step * value for state, value in
                             basis(new_active, radical, h).items()} if step else {})
            actual = old.act(formal, source, h, 2 if label < 8 else 1)
            assert actual == expected, (active, radical, formal)
            formal_checks += 1
            # Test the actual B8 word routine after its charge-dual relabeling.
            packed_target, factor = b8.act_word(1 << formal,
                                                 (active << 8) | radical,
                                                 charge_dual)
            mapped, sign = charge_dual[formal]
            if mapped < 16:
                word_step, target_radical = split.prime_act(mapped, radical)
                if active.bit_count() & 1:
                    word_step = -word_step
                expected_target = (active << 8) | target_radical
            else:
                word_step, target_active = split.g_act(mapped - 16, active)
                expected_target = (target_active << 8) | radical
            assert factor == sign * word_step
            if factor:
                assert packed_target == expected_target
            native_word_checks += 1
        q_split = mrow.q2_apply({(active << 8) | radical: (1, 0)})
        assert all(value[1] == 0 for value in q_split.values())
        q_unit = transport({state: value[0] for state, value in q_split.items()}, h)
        expected_q = {state: 2 * unit_charge(state) * value
                      for state, value in source.items()}
        expected_q = {state: value for state, value in expected_q.items() if value}
        assert q_unit == expected_q, (active, radical)
        charge_checks += 1
    # The prior mixed phase is not native B8 grading.
    old_source = old.basis(1, 1, h)
    step, next_radical = split.prime_act(0, 1)
    wrong_expected = ({state: -step * value
                       for state, value in old.basis(1, next_radical, h).items()}
                      if step else {})
    assert old.act(0, old_source, h, 2) != wrong_expected
    receipt = {
        "schema": "p06-selector-split-to-unit-physical-adapter-independent-audit-v2",
        "passed": True,
        "basis": "U_phys=(-1)^(|R|(|R|+1)/2) U_raw=(-1)^(|A||R|) U_cd",
        "native_B8_action": "radical: (-1)^|A| prime_act; active: g_act",
        "formal_generator_intertwining_checks": formal_checks,
        "direct_B8_single_word_action_checks": native_word_checks,
        "split_q2_to_unit_charge_checks": charge_checks,
        "unit_charge": "-sum_(occupied bit i) (-1)^popcount(i)",
        "old_U_cd_phase_mutation_detected": True,
        "scope": "Exact native B8 generator and split q2 projector transport to unit Fock on 64 selected basis labels. It fixes the state convention for C_sigma and Fhat joins, not a selector outcome.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (Path(old.__file__), Path(b8.__file__),
                                      Path(mrow.__file__), old.GAMMA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
