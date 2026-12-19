#!/usr/bin/env python3
"""Independent Racah-Speiser N1 total-768 multiplicity and source audit."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

import p06_grade18_h3_type768_character as spin9

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-selector-n1-total768-survivor-character.json"
MEMBERSHIP = P06 / "actual-image-selector-n1-128-source-membership.json"
LEFT44 = P06 / "actual-image-selector-n1-44-left576-128-source-screen.json"
LEFT84 = P06 / "actual-image-selector-n1-84-left432-128-source-screen.json"
OUT = P06 / "actual-image-selector-n1-total768-character-independent-audit.json"
TARGET = (3, 3, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def racah(left, right):
    shifted_left = tuple(left[i] + spin9.RHO[i] for i in range(4))
    shifted_target = tuple(TARGET[i] + spin9.RHO[i] for i in range(4))
    total = 0
    for permutation in itertools.permutations(range(4)):
        inversion = sum(permutation[i] > permutation[j]
                        for i in range(4) for j in range(i + 1, 4))
        for signs in itertools.product((-1, 1), repeat=4):
            image = tuple(signs[i] * shifted_left[permutation[i]] for i in range(4))
            needed = tuple(shifted_target[i] - image[i] for i in range(4))
            total += (-1 if inversion & 1 else 1) * math.prod(signs) * right.get(needed, 0)
    return total


def main() -> None:
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"]
    right84 = spin9.exterior(spin9.VECTOR, 3)
    right128 = spin9.tensor(Counter(spin9.VECTOR), Counter(spin9.SPINOR))
    right128.subtract(Counter(spin9.SPINOR))
    right44 = Counter(spin9.add(spin9.VECTOR[i], spin9.VECTOR[j])
                      for i, j in itertools.combinations_with_replacement(range(9), 2))
    right44[(0, 0, 0, 0)] -= 1
    counts = {}
    for sector, right in (("44", right84), ("84", right84), ("128", right128)):
        rows = producer["tensor_multiplicities"][sector]
        values = []
        for row in rows:
            value = racah(tuple(row["left_doubled_highest"]), right)
            assert value == row["total768_copies_with_right_spectator"]
            values.append(value)
        counts[sector] = values
    assert sum(counts["44"]) == 2 and sum(counts["84"]) == 6
    assert sum(counts["128"]) == 10
    physical84_right44 = [racah(tuple(row["left_doubled_highest"]), right44)
                          for row in producer["tensor_multiplicities"]["84"]]
    assert physical84_right44 == [1, 1, 0, 0]
    membership = json.loads(MEMBERSHIP.read_text())
    survivors128 = [entry["doubled_highest"] for entry in membership["entries"]
                    if entry["all_256_split_constraints_zero"]]
    assert survivors128 == [[4, 2, 0, 0], [2, 2, 0, 0], [2, 0, 0, 0]]
    left44 = json.loads(LEFT44.read_text())
    assert left44["left576_all256_native_split_C_sigma_columns_zero"]
    assert left44["left128_two_copy_constraint_rank"] == 2
    left84 = json.loads(LEFT84.read_text())
    assert left84["passed"]
    assert producer["conditional_live_total768_copies_in_these_right_sectors"] == 4
    receipt = {
        "schema": "p06-selector-n1-total768-character-independent-audit-v1",
        "passed": True,
        "target_doubled_highest": list(TARGET),
        "racah_speiser_counts": counts,
        "physical84_right44_counts": physical84_right44,
        "original_total768_copies": sum(sum(values) for values in counts.values()) + sum(physical84_right44),
        "conditional_live_channels": [
            "physical44-left576-right84", "physical84-left16-right84",
            "physical128-left231-right128", "physical128-left36-right128"],
        "frame_status": "NATIVE_SPLIT_SOURCE_ONLY",
        "valid_unit_Fhat_inference": False,
        "scope": "Independent exact Racah-Speiser count and saved-source binding at normalized nonnull p=z. Four conditional N1 total768 source channels remain after native split constraints in that frame. This is not the regular null-DVR leading-source lattice: singular boost transport can mix radical degree and s-valuation. It does not solve the selector.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, MEMBERSHIP, LEFT44, LEFT84,
                                      Path(spin9.__file__))},
    }
    assert receipt["original_total768_copies"] == 20
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
