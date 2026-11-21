#!/usr/bin/env python3
"""Independent B4 character count for necessary theta-ten source blocks."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta10_lift_preflight.json"
OUT = BASE / "theta10_necessary_character_independent_audit.json"
TARGETS = {"36": (2, 2, 0, 0), "84": (2, 2, 2, 0), "126": (2, 2, 2, 2)}
RHO = (7, 5, 3, 1)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inversion_sign(perm):
    return -1 if sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4)) & 1 else 1


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    spinor_weights = [tuple(spin.sw(i)) for i in range(16)]
    exterior = []
    for k in range(11):
        exterior.append(Counter(tuple(sum(spinor_weights[i][a] for i in word) for a in range(4))
                                for word in itertools.combinations(range(16), k)))
    Weyl = []
    for permutation in itertools.permutations(range(4)):
        sign = inversion_sign(permutation)
        for flips in itertools.product((-1, 1), repeat=4):
            Weyl.append((tuple(flips[a]*RHO[permutation[a]] for a in range(4)),
                         sign*flips[0]*flips[1]*flips[2]*flips[3]))
    assert len(Weyl) == 384
    counts = {}
    for k in range(3, 7):
        weight_product = Counter()
        for left, u in exterior[k].items():
            for right, v in exterior[10-k].items():
                weight_product[tuple(left[a]+right[a] for a in range(4))] += u*v
        row = {}
        for label, highest in TARGETS.items():
            shifted = tuple(highest[a]+RHO[a] for a in range(4))
            multiplicity = 0
            for permutation in itertools.permutations(range(4)):
                parity = inversion_sign(permutation)
                for flips in itertools.product((-1, 1), repeat=4):
                    query = tuple(flips[a]*shifted[permutation[a]]-RHO[a] for a in range(4))
                    multiplicity += parity*flips[0]*flips[1]*flips[2]*flips[3]*weight_product[query]
            row[label] = multiplicity
        row["physical_total"] = row["36"]+2*row["84"]+row["126"]
        assert row == primary["theta10_source_by_radical_degree"][k]
        counts[str(k)] = row
    assert sum(row["physical_total"] for row in counts.values()) == 444
    report = {
        "schema": "direct-splitting-fourform330-theta10-necessary-character-independent-audit-v1",
        "passed": True,
        "B4_weyl_elements": len(Weyl),
        "radical_degree_source_counts": counts,
        "necessary_physical_source_channels": 444,
        "primary_sha256": sha(PRIMARY),
        "scope": "Exact Spin9 character inventory for theta-ten radical degrees3..6. It does not construct highest seeds, ordinary derivative image, or a momentum lift.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
