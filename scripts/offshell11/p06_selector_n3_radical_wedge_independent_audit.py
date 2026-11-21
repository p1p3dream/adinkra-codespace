#!/usr/bin/env python3
"""Full all-state six-permutation check of radical exterior three-words."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-n3-radical-wedge-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    count = 0
    for triple in itertools.combinations(range(16), 3):
        for initial in range(256):
            result = defaultdict(int)
            for word in itertools.permutations(triple):
                parity = sum(word[i] > word[j] for i in range(3)
                             for j in range(i + 1, 3)) & 1
                coefficient = -1 if parity else 1
                state = initial
                for generator in reversed(word):
                    step, state = split.prime_act(generator, state)
                    coefficient *= step
                    if not coefficient:
                        break
                if coefficient:
                    result[state] += coefficient
            assert all(value % 6 == 0 for value in result.values())
            exterior = {key: value // 6 for key, value in result.items() if value}
            assert exterior == split.radial_w3(*triple, initial)
            count += 1
    receipt = {
        "schema": "p06-selector-n3-radical-wedge-independent-audit-v1",
        "passed": True,
        "ordered_triples": 560,
        "radical_states": 256,
        "actions_checked": count,
        "identity": "W(r_a wedge r_b wedge r_c)=alternating sum of six Clifford products divided by 6",
        "scope": "Exact all-state N3 exterior normalization and metric-contraction check. It does not audit physical tensor conversion, Morita pairing or Fhat.",
        "input_sha256": {str(Path(split.__file__).relative_to(ROOT)): sha(Path(split.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), count)


if __name__ == "__main__":
    main()
