#!/usr/bin/env python3
"""Audit omitted all11 auxiliary irreps for the selected old-A3 reverse map."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from direct_splitting_p04_w320_projected_gauge_rank_search import source_labels
from direct_p04_w320_s32_corrected_reverse_scan_v2 import s32_columns
import direct_p04_w320_mixed_joint_raw87_separator_v1 as reverse

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SURVIVOR = BASE / "w320_s32_no_derivative_return_survivor_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
OUT = BASE / "w320_s32_auxiliary_reverse_inventory_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    survivor = json.loads(SURVIVOR.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert survivor["passed"] and solution["passed"]
    w320 = source_labels()
    spinor = s32_columns()
    coefficients = {int(index): Fraction(value) for index, value in
                    survivor["coefficient_vector"]}
    inventory = {}
    for item in solution["per_irrep"]:
        name = item["irrep"]
        old_nonzero = [sum(Fraction(value) != 0 for value in row)
                       for row in item["coefficient_matrix"]]
        new_w320 = [(index, str(value), w320[index])
                    for index, value in coefficients.items()
                    if index < 69 and w320[index][0] == name]
        new_s32 = [(index, str(value), spinor[index - 87])
                   for index, value in coefficients.items()
                   if index >= 87 and spinor[index - 87][0] == name]
        inventory[name] = {
            "old_copies": len(item["coefficient_matrix"]),
            "old_nonzero_orders_by_copy": old_nonzero,
            "new_W320_columns": new_w320,
            "new_S32_columns": new_s32,
        }
    omitted = ("form4", "form5", "hook4", "hook5")
    assert all(not any(inventory[name]["old_nonzero_orders_by_copy"])
               and not inventory[name]["new_W320_columns"]
               and not inventory[name]["new_S32_columns"]
               for name in omitted)
    assert inventory["form0"]["old_nonzero_orders_by_copy"] == [0, 1]
    assert len(inventory["form0"]["new_W320_columns"]) == 1
    assert not inventory["form0"]["new_S32_columns"]
    assert reverse.REVERSE[0] == ("form0", 0, 0, 14, 0)
    report = {
        "schema": "direct-p04-w320-s32-auxiliary-reverse-inventory-v1",
        "passed": True,
        "per_irrep": inventory,
        "high_irreps_zero_old_and_new": list(omitted),
        "scalar_copy_alignment": "The raw W320 scalar label is a single active scalar channel rather than a physical copy number. The reverse-row producer pairs that channel with all11 form0 copy1, the sole nonzero archived scalar Y coefficient. Form0 copy0 has zero old Y and is assigned zero new source in this candidate.",
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (SURVIVOR, SOLUTION, Path(reverse.__file__), Path(__file__))
        },
        "scope": "Coefficient inventory, not a new device calculation. With the active scalar copy alignment used in the reverse-row producer, omitted high irreps contribute zero to the selected old-A3 reverse map. This does not establish all other supercharge equations or off-shell closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), list(omitted), inventory["form0"]["old_nonzero_orders_by_copy"])


if __name__ == "__main__":
    main()
