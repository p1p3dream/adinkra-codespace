#!/usr/bin/env python3
"""Character audit of the omitted right-active Morita spectator."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade18_h3_type768_character as spin9

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-selector-three-factor-morita-character-audit.json"
MORITA = ROOT / "docs/constrained-construction-new-graviton-preimage-independent-audit-20260913.md"
ACTUAL = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    vector = spin9.VECTOR
    spinor = spin9.SPINOR
    physical44 = Counter(spin9.add(vector[i], vector[j])
                         for i, j in itertools.combinations_with_replacement(range(9), 2))
    physical44[(0, 0, 0, 0)] -= 1
    physical84 = spin9.exterior(vector, 3)
    physical128 = spin9.tensor(Counter(vector), Counter(spinor))
    physical128.subtract(Counter(spinor))
    physical = {"44": physical44, "84": physical84, "128": physical128}
    assert {key: sum(row.values()) for key, row in physical.items()} == {
        "44": 44, "84": 84, "128": 128}
    spin16 = (1, 1, 1, 1)
    spin768 = (3, 3, 3, 1)
    assert spin9.multiplicity(spin9.tensor(Counter(spinor), physical84), spin768) == 1
    levels = {}
    for n in range(4):
        exterior = spin9.exterior(spinor, n)
        entries = {}
        for left_name, left_physical in physical.items():
            reduced = spin9.tensor(left_physical, exterior)
            entry = {
                "reduced_left_type16": spin9.multiplicity(reduced, spin16),
                "reduced_left_type768": spin9.multiplicity(reduced, spin768),
                "total_type768_by_right_spectator": {
                    right_name: spin9.multiplicity(spin9.tensor(reduced, right_physical), spin768)
                    for right_name, right_physical in physical.items()},
            }
            entries[left_name] = entry
        levels[str(n)] = entries
    assert [levels[str(n)]["84"]["reduced_left_type16"] for n in range(4)] == [0, 1, 0, 2]
    assert levels["2"]["128"]["reduced_left_type16"] == 2
    assert levels["3"]["44"]["reduced_left_type16"] == 1
    assert levels["1"]["84"]["total_type768_by_right_spectator"]["84"] == 6
    assert levels["2"]["128"]["total_type768_by_right_spectator"]["84"] == 23
    report = {
        "schema": "p06-selector-three-factor-morita-character-audit-v1",
        "passed": True,
        "physical_factor_dimensions": {name: sum(row.values()) for name, row in physical.items()},
        "right_active_inverse_morita": "h tensor a tensor r maps to (-1)^(|a||h|) a (C_F J^-1 h)^T tensor r",
        "type768_in_reduced16_tensor_right84": 1,
        "levels": levels,
        "specific_gap": "The reduced-left N1,N2,N3 type16 multiplicities are 1,2,3. Coupling each to right-active physical84 yields total type768 channels omitted by correction inventories that count only reduced-left type768. The actual-source theorem kills M_sigma and N_old on complete reduced-left type16, so these are not excluded by the prior N_old rank witnesses. Nonzero Fhat image and engineering compatibility still require exact tests.",
        "inference_boundary": "This character calculation invalidates completeness of the old four-copy/one-copy/two-copy total-type768 correction assumptions. It does not construct a repairing correction, nor disprove the raw right-Q target arithmetic or strict source-level C_sigma/Hom screens.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (MORITA, ACTUAL)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
