#!/usr/bin/env python3
"""Exact Smith valuations of the eight 4-by-4 near-null rotor blocks."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BLOCKS = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_nearnull_rotor_pair_blocks_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_rotor_pair_smith_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant_polynomial(a, b):
    coefficients = [0] * 5
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(4) for j in range(i + 1, 4))
        terms = [1]
        for row, column in enumerate(permutation):
            nxt = [0] * (len(terms) + 1)
            for degree, value in enumerate(terms):
                nxt[degree] += value * a[row][column]
                nxt[degree + 1] += value * b[row][column]
            terms = nxt
        for degree, value in enumerate(terms):
            coefficients[degree] += (-1 if inversions & 1 else 1) * value
    return coefficients


def main():
    assert not OUT.exists()
    data = json.loads(BLOCKS.read_text())
    assert data["passed"] and len(data["blocks"]) == 8
    records = []
    for block in data["blocks"]:
        a = block["constant_block"]
        b = block["linear_block"]
        # The upper-left unit minor proves two valuation-zero pivots.
        upper = a[0][0] * a[1][1] - a[0][1] * a[1][0]
        assert abs(upper) == 1
        assert all(a[row] == [0] * 4 for row in (2, 3))
        det = determinant_polynomial(a, b)
        assert det[:2] == [0, 0] and abs(det[2]) == 4
        assert det[3:] == [0, 0]
        # Rank at t=0 is exactly two and determinant valuation is two.
        # Over Q[[t]] the invariant valuations are therefore 0,0,1,1.
        records.append({"annihilator_bits": block["annihilator_bits"],
                        "determinant_coefficients": det,
                        "smith_valuations": [0, 0, 1, 1]})
    result = {
        "schema": "coupled-vector-320-rotor-pair-smith-v1",
        "passed": True,
        "local_blocks": records,
        "full_spinor_rotor_smith_valuations": [0] * 16 + [1] * 16,
        "full_spinor_rotor_determinant_valuation": 16,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (BLOCKS, Path(__file__))},
        "boundary": "Smith data of the 32-by-32 spinor frame rotor only. Exterior/Fock transport and the coupled image lattice may have different valuations and are not determined here.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "valuations": [0, 0, 1, 1]}))


if __name__ == "__main__":
    main()
