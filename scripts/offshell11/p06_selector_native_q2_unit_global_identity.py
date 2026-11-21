#!/usr/bin/env python3
"""Exact native split q2 polynomial versus archived unit charge on every state."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as unit
import p06_selector_split_to_unit_fock_adapter as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-native-q2-unit-global-identity.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    h = adapter.load_h()
    columns = [[(index, int(value)) for index, value in enumerate(h[:, formal]) if value]
               for formal in range(32)]
    assert all(len(column) == 2 for column in columns)

    def numerator(formal, state):
        out = []
        for generator, coefficient in columns[formal]:
            step, target = unit.generator_action(generator, state)
            if step:
                out.append((target, coefficient * step))
        return out

    nonzero_charge = zero_charge = off_diagonal = 0
    max_residual = 0
    for state in range(1 << 16):
        result = defaultdict(int)
        for radial in range(16):
            coefficient = split.radial_b(radial, 15 - radial)
            for intermediate, first in numerator(radial, state):
                for target, second in numerator(16 + 15 - radial, intermediate):
                    result[target] += coefficient * first * second
        assert all(value % 2 == 0 for value in result.values())
        result = {target: value // 2 for target, value in result.items() if value}
        charge = -sum((-1 if bit.bit_count() & 1 else 1)
                      for bit in range(16) if state >> bit & 1)
        expected = {state: 2 * charge} if charge else {}
        assert result == expected, (state, result, expected)
        if charge:
            nonzero_charge += 1
        else:
            zero_charge += 1
        off_diagonal += sum(target != state for target in result)
        max_residual = max(max_residual, max((abs(value) for value in result.values()), default=0))
    receipt = {
        "schema": "p06-selector-native-q2-unit-global-identity-v1",
        "passed": True,
        "unit_fock_states_checked": 1 << 16,
        "nonzero_charge_states": nonzero_charge,
        "zero_charge_states": zero_charge,
        "off_diagonal_entries": off_diagonal,
        "maximum_absolute_charge_eigenvalue_times_two": max_residual,
        "native_split_polynomial": "q2_apply = sum_a c_a t_(15-a) r_a, where c_a=radial_b(a,15-a); prime_active=(-1)^(|A|+1)g_active converts the native q2_apply sign exactly",
        "unit_polynomial": "Under H, sum c_a H(t_(15-a)) H(r_a)/2 = 2 q_unit; q_unit(state)=-sum_(occupied i)(-1)^popcount(i)",
        "scope": "Global exact q2 polynomial identity on the entire 65,536-state unit Fock basis. Combined with native U_phys generator intertwining, it transports M=q8 between native split and unit frames. B8/N_old uses the same formal generators and their archived ordered word, but its separate polynomial coefficients remain bound by their saved receipts.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (adapter.GAMMA, Path(adapter.__file__),
                          Path(split.__file__), Path(unit.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), nonzero_charge, zero_charge)


if __name__ == "__main__":
    main()
