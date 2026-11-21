#!/usr/bin/env python3
"""Exact Racah-Speiser reduction of N1 total Spin9 type768 channels."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

import p06_grade18_h3_type768_character as spin9

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
LEFT = BASE / "actual-image-selector-n1-complete-left-character.json"
THREE = BASE / "actual-image-selector-three-factor-morita-character-audit.json"
PHYS128 = BASE / "actual-image-selector-n1-128-source-membership.json"
PHYS44 = BASE / "actual-image-selector-n1-44-left576-128-source-screen.json"
PHYS84 = BASE / "actual-image-selector-n1-84-left432-128-source-screen.json"
LEFT768 = BASE / "actual-image-curvature-fourform-selector-n1-left768-independent-audit.json"
OUT = BASE / "actual-image-selector-n1-total768-survivor-character.json"
TARGET = (3, 3, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tensor_multiplicity(left_highest: tuple[int, ...], right_character: Counter) -> int:
    rho = spin9.RHO
    shifted_left = [left_highest[i] + rho[i] for i in range(4)]
    shifted_target = [TARGET[i] + rho[i] for i in range(4)]
    total = 0
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(4) for j in range(i + 1, 4))
        permutation_sign = -1 if inversions & 1 else 1
        for signs in itertools.product((-1, 1), repeat=4):
            weight = tuple(shifted_target[i] - signs[i] * shifted_left[permutation[i]]
                           for i in range(4))
            total += permutation_sign * math.prod(signs) * right_character.get(weight, 0)
    return total


def main() -> None:
    left = json.loads(LEFT.read_text())
    three = json.loads(THREE.read_text())
    physical128 = json.loads(PHYS128.read_text())
    physical44 = json.loads(PHYS44.read_text())
    physical84 = json.loads(PHYS84.read_text())
    left768 = json.loads(LEFT768.read_text())
    assert all(item["passed"] for item in (left, three, physical128, physical44, physical84, left768))
    vector, spinor = spin9.VECTOR, spin9.SPINOR
    right84 = spin9.exterior(vector, 3)
    right44 = Counter(spin9.add(vector[i], vector[j])
                      for i, j in itertools.combinations_with_replacement(range(9), 2))
    right44[(0, 0, 0, 0)] -= 1
    right128 = spin9.tensor(Counter(vector), Counter(spinor))
    right128.subtract(Counter(spinor))
    right_by_sector = {"44": right84, "84": right84, "128": right128}
    rows = {}
    for sector in ("44", "84", "128"):
        rows[sector] = []
        for entry in left["decomposition"][sector]:
            weight = tuple(entry["doubled_highest"])
            multiplicity = tensor_multiplicity(weight, right_by_sector[sector])
            assert multiplicity >= 0
            rows[sector].append({"left_doubled_highest": list(weight),
                                 "left_dimension": entry["dimension"],
                                 "total768_copies_with_right_spectator": multiplicity})
    assert [row["total768_copies_with_right_spectator"] for row in rows["128"]] == [3, 2, 1, 0, 2, 1, 1, 0]
    assert [sum(row["total768_copies_with_right_spectator"] for row in rows[sector])
            for sector in ("44", "84", "128")] == [2, 6, 10]
    assert sum(sum(row["total768_copies_with_right_spectator"] for row in block)
               for block in rows.values()) == 18
    # The triple-factor receipt counts physical84 right sectors in a different
    # grouping and includes the physical128-right correction channels; its
    # direct total is 20. Here the 44/84 left sectors also have right44 copies.
    assert sum(sum(entry["total_type768_by_right_spectator"].values())
               for entry in three["levels"]["1"].values()) == 20
    physical84_right44 = [tensor_multiplicity(tuple(row["left_doubled_highest"]), right44)
                          for row in rows["84"]]
    assert physical84_right44 == [1, 1, 0, 0]
    survived128 = {tuple(item["doubled_highest"])
                   for item in physical128["entries"] if item["all_256_split_constraints_zero"]}
    assert survived128 == {(4, 2, 0, 0), (2, 2, 0, 0), (2, 0, 0, 0)}
    live128 = sum(row["total768_copies_with_right_spectator"]
                  for row in rows["128"] if tuple(row["left_doubled_highest"]) in survived128)
    assert live128 == 2
    # The 44 left128 two-copy isotypic with the 84 left128 is excluded by
    # the exact two-column constraint minor in PHYS44.
    assert physical44["left128_two_copy_constraint_rank"] == 2
    assert physical44["left576_all256_native_split_C_sigma_columns_zero"]
    assert physical84["entries"][0]["native_split_constraint_diagnostics"][4]["N_old_support"]
    live44 = 1  # left576 tensor right84
    live84 = 1  # left16 tensor right84, pinned type16 source theorem
    receipt = {
        "schema": "p06-selector-n1-total768-survivor-character-v1",
        "passed": True,
        "target_doubled_highest": list(TARGET),
        "tensor_multiplicities": rows,
        "sector_counts_with_right84_or_right128": {"44": 2, "84": 6, "128": 10},
        "physical84_left_to_right44_total768_counts": physical84_right44,
        "extra_right44_channels_excluded_by_left768_and_left432_N_old": 2,
        "physical128_left_survivors_after_full256_C": [list(weight) for weight in sorted(survived128)],
        "physical128_live_total768_copies": live128,
        "physical44_live_total768_copies": live44,
        "physical84_live_total768_copies": live84,
        "conditional_live_total768_copies_in_these_right_sectors": live44 + live84 + live128,
        "scope": "Exact Racah-Speiser tensor multiplicities and a conditional reduction from all 20 total768 channels to four using saved native-split source constraints. The two right44 channels arise from physical84 left768/left432 and have N_old witnesses. This is a source-character reduction, not a complete Fhat correction-image or selector verdict.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (LEFT, THREE, PHYS128, PHYS44, PHYS84, LEFT768,
                                      Path(spin9.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
