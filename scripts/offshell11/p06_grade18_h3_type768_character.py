#!/usr/bin/env python3
"""Exact Spin9 type768 multiplicities in h3/N3 correction envelopes."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade18-h3-type768-character.json"
RHO = (7, 5, 3, 1)
VECTOR = [(0, 0, 0, 0)]
for axis in range(4):
    for sign in (-2, 2):
        row = [0] * 4
        row[axis] = sign
        VECTOR.append(tuple(row))
SPINOR = list(itertools.product((-1, 1), repeat=4))


def add(*vectors):
    return tuple(sum(v[i] for v in vectors) for i in range(4))


def tensor(a: Counter, b: Counter) -> Counter:
    result = Counter()
    for x, mx in a.items():
        for y, my in b.items():
            result[add(x, y)] += mx * my
    return result


def exterior(weights, degree: int) -> Counter:
    return Counter(add(*(weights[i] for i in indices))
                   for indices in itertools.combinations(range(len(weights)), degree))


def orbit():
    out = []
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j] for i in range(4) for j in range(i + 1, 4))
        parity = -1 if inversions & 1 else 1
        for signs in itertools.product((-1, 1), repeat=4):
            out.append((tuple(signs[i] * RHO[permutation[i]] for i in range(4)),
                        parity * math.prod(signs)))
    assert len(out) == 384
    return out


ORBIT = orbit()


def multiplicity(character: Counter, target: tuple[int, ...]) -> int:
    shifted = add(target, RHO)
    return sum(sign * character.get(tuple(shifted[i] - element[i] for i in range(4)), 0)
               for element, sign in ORBIT)


def main() -> None:
    spin3 = exterior(SPINOR, 3)
    physical84 = exterior(VECTOR, 3)
    physical44 = Counter(add(VECTOR[i], VECTOR[j])
                         for i, j in itertools.combinations_with_replacement(range(9), 2))
    physical44[(0, 0, 0, 0)] -= 1
    target = (3, 3, 3, 1)
    counts = {
        "84_tensor_Lambda3_16": multiplicity(tensor(physical84, spin3), target),
        "44_tensor_Lambda3_16": multiplicity(tensor(physical44, spin3), target),
    }
    assert sum(physical84.values()) == 84 and sum(physical44.values()) == 44
    assert sum(spin3.values()) == 560
    assert all(value >= 0 for value in counts.values())
    receipt = {
        "schema": "p06-grade18-h3-type768-character-v1", "passed": True,
        "target_doubled_highest": target,
        "correction_envelope_dimensions": {"physical84": 84, "physical44": 44,
                                            "radical_Lambda3_spinor16": 560},
        "type768_multiplicities": counts,
        "scope": "Necessary Spin9 character inventory for possible h3/N3 corrections. It does not establish C_sigma membership, Fhat correction image, or selector inclusion.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(), counts)


if __name__ == "__main__":
    main()
