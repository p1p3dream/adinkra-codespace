#!/usr/bin/env python3
"""Check commutator and metric-subtracted radical bivectors on all states."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import p06_fourform_selector_n2_left16_probe as archived
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-n2-radical-wedge-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    count = complementary = 0
    for a, b in itertools.combinations(range(16), 2):
        if split.radial_b(a, b):
            complementary += 1
        for state in range(256):
            first, mid = split.prime_act(b, state)
            second, target = split.prime_act(a, mid) if first else (0, state)
            third, mid2 = split.prime_act(a, state)
            fourth, target2 = split.prime_act(b, mid2) if third else (0, state)
            numerator = {}
            if first * second:
                numerator[target] = numerator.get(target, 0) + first * second
            if third * fourth:
                numerator[target2] = numerator.get(target2, 0) - third * fourth
            assert all(value % 2 == 0 for value in numerator.values())
            half = {key: value // 2 for key, value in numerator.items() if value}
            assert half == archived.radial_w2(a, b, state)
            count += 1
    receipt = {
        "schema": "p06-selector-n2-radical-wedge-independent-audit-v1",
        "passed": True,
        "ordered_pairs": 120,
        "complementary_metric_pairs": complementary,
        "state_actions_checked": count,
        "identity": "(r_a r_b-r_b r_a)/2 = r_a r_b-B_r(a,b) for a<b",
        "scope": "Exact all-state bivector-order and contraction check for the N2 selector row. It does not audit physical tensor conversion or Fhat.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (Path(archived.__file__), Path(split.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), count, complementary)


if __name__ == "__main__":
    main()
