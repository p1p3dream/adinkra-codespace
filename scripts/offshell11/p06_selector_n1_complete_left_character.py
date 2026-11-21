#!/usr/bin/env python3
"""Exact complete reduced-left Spin9 N1 character inventory."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import p06_grade18_h3_type768_character as spin9

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
THREE = BASE / "actual-image-selector-three-factor-morita-character-audit.json"
OUT = BASE / "actual-image-selector-n1-complete-left-character.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dimension(weight: tuple[int, ...]) -> int:
    rho = spin9.RHO
    shifted = [weight[i] + rho[i] for i in range(4)]
    result = Fraction(1)
    for i in range(4):
        result *= Fraction(shifted[i], rho[i])
        for j in range(i + 1, 4):
            result *= Fraction(shifted[i] ** 2 - shifted[j] ** 2,
                               rho[i] ** 2 - rho[j] ** 2)
    assert result.denominator == 1
    return int(result)


def main() -> None:
    three = json.loads(THREE.read_text())
    assert three["passed"]
    vector, spinor = spin9.VECTOR, spin9.SPINOR
    physical44 = Counter(spin9.add(vector[i], vector[j])
                         for i, j in itertools.combinations_with_replacement(range(9), 2))
    physical44[(0, 0, 0, 0)] -= 1
    physical84 = spin9.exterior(vector, 3)
    physical128 = spin9.tensor(Counter(vector), Counter(spinor))
    physical128.subtract(Counter(spinor))
    physical = {"44": physical44, "84": physical84, "128": physical128}
    expected = {
        "44": [(5, 1, 1, 1), (3, 1, 1, 1)],
        "84": [(3, 3, 3, 1), (3, 3, 1, 1), (3, 1, 1, 1), (1, 1, 1, 1)],
        "128": [(4, 2, 2, 2), (4, 2, 2, 0), (4, 2, 0, 0), (4, 0, 0, 0),
                (2, 2, 2, 2), (2, 2, 2, 0), (2, 2, 0, 0), (2, 0, 0, 0)],
    }
    decomposition = {}
    for name, character in physical.items():
        tensor = spin9.tensor(character, Counter(spinor))
        candidates = sorted({tuple(sorted((abs(x) for x in weight), reverse=True))
                             for weight in tensor}, reverse=True)
        rows = []
        for weight in candidates:
            multiplicity = spin9.multiplicity(tensor, weight)
            if multiplicity:
                assert multiplicity == 1
                rows.append({"doubled_highest": list(weight),
                             "multiplicity": multiplicity,
                             "dimension": dimension(weight)})
        assert [tuple(row["doubled_highest"]) for row in rows] == expected[name]
        assert sum(row["dimension"] for row in rows) == sum(tensor.values())
        decomposition[name] = rows
    assert sum(len(rows) for rows in decomposition.values()) == 14
    assert sum(row["dimension"] for rows in decomposition.values() for row in rows) == 4096
    assert sum(sum(entry["total_type768_by_right_spectator"].values())
               for entry in three["levels"]["1"].values()) == 20
    receipt = {
        "schema": "p06-selector-n1-complete-left-character-v1",
        "passed": True,
        "reduced_left_module": "(44 plus 84 given even parity, 128 given odd parity) tensor radical Spin9 spinor16 at N1",
        "reduced_left_dimension": 4096,
        "reduced_left_irrep_copies": 14,
        "decomposition": decomposition,
        "total_type768_copies_after_right_physical_spectator": 20,
        "scope": "Exact representation inventory only. It gives the complete left-type list and a finite target for typed C_sigma/Fhat tests, but does not classify the constrained correction kernel or settle a selector equation.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (THREE, Path(spin9.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
