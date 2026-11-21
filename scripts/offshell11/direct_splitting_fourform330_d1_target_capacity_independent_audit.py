#!/usr/bin/env python3
"""Independent B4 character bound for projected-D theta correction images."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = DIR / "target_capacity_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exterior_weights(degrees=(3, 5)):
    labels = list(itertools.product((-1, 1), repeat=4)) * 2
    answer = {}
    for degree in degrees:
        counts = Counter()
        for word in itertools.combinations(range(32), degree):
            counts[tuple(sum(labels[i][a] for i in word) for a in range(4))] += 1
        answer[degree] = counts
    return answer


def weyl():
    rho = (7, 5, 3, 1)
    answer = []
    for perm in itertools.permutations(range(4)):
        inversions = sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
        for signs in itertools.product((-1, 1), repeat=4):
            parity = (-1 if inversions & 1 else 1)
            for sign in signs:
                parity *= sign
            answer.append((tuple(signs[a] * rho[perm[a]] for a in range(4)), parity))
    assert len(answer) == 384
    return rho, answer


def multiplicity(character, highest, rho, group):
    return sum(parity * character.get(tuple(highest[i] + rho[i] - shifted[i]
                                             for i in range(4)), 0)
               for shifted, parity in group)


def main():
    characters = exterior_weights()
    rho, group = weyl()
    rows = {}
    for degree in (3, 5):
        spin16 = multiplicity(characters[degree], (1, 1, 1, 1), rho, group)
        spin128 = multiplicity(characters[degree], (3, 1, 1, 1), rho, group)
        capacity = 4 * spin16 + 2 * spin128
        rows[str(degree)] = {"spin16_multiplicity": spin16,
                             "spin128_multiplicity": spin128,
                             "W320_singlet_capacity": capacity,
                             "exterior_dimension": sum(characters[degree].values())}
    assert rows["3"] == {"spin16_multiplicity": 4, "spin128_multiplicity": 6,
                         "W320_singlet_capacity": 28, "exterior_dimension": 4960}
    assert rows["5"] == {"spin16_multiplicity": 10, "spin128_multiplicity": 24,
                         "W320_singlet_capacity": 88, "exterior_dimension": 201376}
    report = {
        "schema": "strict-fourform330-w320-target-capacity-independent-audit-v1",
        "passed": True,
        "Spin9_branching": "At fixed momentum V11=9+1+1 and S32=16+16, so W320=(V11 tensor S32)-S32=4·16+2·128.",
        "rows": rows,
        "consequence": "Any Spin9-equivariant theta4 correction map has image rank at most 28 in the theta3 W320 target; any theta6 correction map has rank at most 88 in the theta5 target. Previous raw ranks 30 and 105 prove their source or derivative adapter was non-equivariant, not injectivity.",
        "scope": "Character capacity only; it does not compute repaired image rank, defects, or liftability.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
