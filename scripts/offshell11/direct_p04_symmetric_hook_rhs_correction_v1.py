#!/usr/bin/env python3
"""Audit archived P04 gauge RHS with both symmetric-hook orientations."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SEPARATORS = (
    "w320_mixed_joint_raw87_separator_v1.json",
    "w1408_hook3_eight_row_obstruction_v1.json",
    "w1408_two_channel_eight_row_obstruction_v1.json",
)
OUT = BASE / "p04_symmetric_hook_rhs_correction_v1.json"
DEN = 38720


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    solution = json.loads(SOLUTION.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    coefficients = {
        item["irrep"]: [[int(Fraction(value) * DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, value) for i, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3

    def old_gauge_rhs(row):
        alpha = row["source_charge"]
        beta = row["old_auxiliary_charge"]
        epsilon = row["old_gauge_spinor"]
        old = 0
        by_irrep = {}
        for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3"):
            orders = (gate.FORM_ORDERS if name.startswith("form") else
                      gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
            subtotal = 0
            for copy, index, source_value in gate.sources(name, epsilon, beta):
                for q, order in enumerate(orders):
                    coefficient = coefficients[name][copy][q]
                    if not coefficient:
                        continue
                    full = [0] * 352
                    gate.accumulate_y(full, name, index, order, alpha,
                                      source_value * coefficient)
                    subtotal += sum(value * full[i] for i, value in bf_nonzero)
            by_irrep[name] = subtotal
            old += subtotal
        return -old, by_irrep

    corrections = {}
    row_details = {}
    for i, row in enumerate(preflight["pivot_rows"]):
        if row["kind"] != "gauge":
            continue
        correct, contributions = old_gauge_rhs(row)
        old = row["row"][-1]
        row_details[f"seed:{i}"] = {
            "stored_rhs": old, "correct_rhs": correct,
            "old_irrep_contributions": contributions,
        }
        if correct != old:
            corrections[f"seed:{i}"] = {"stored_rhs": old, "correct_rhs": correct}
    assert set(corrections) == {"seed:16", "seed:17", "seed:18"}
    assert all(value["correct_rhs"] == 0 for value in row_details.values())

    separator_checks = {}
    for filename in SEPARATORS:
        path = BASE / filename
        data = json.loads(path.read_text())
        dual = data.get("exact_separator", data.get("separator"))
        inputs = data["separator_input_rows"]
        old_rhs = sum(Fraction(weight) * Fraction(inputs[key][-1])
                      for key, weight in dual)
        new_rhs = sum(Fraction(weight) * (
            corrections[key]["correct_rhs"] if key in corrections else Fraction(inputs[key][-1])
        ) for key, weight in dual)
        assert old_rhs != 0 and new_rhs == 0, (filename, old_rhs, new_rhs)
        separator_checks[filename] = {
            "stored_dual_rhs": str(old_rhs), "correct_dual_rhs": str(new_rhs),
            "source_columns_unchanged": True,
            "claimed_augmented_contradiction_invalid": True,
        }

    result = {
        "schema": "direct-p04-symmetric-hook-rhs-correction-v1",
        "passed": True,
        "status": "withdraws three archived separator contradictions",
        "reason": "Archived old-gauge RHS used y_word once for off-diagonal hook1, but the dual symmetric basis requires both ordered orientations; accumulate_y includes both.",
        "bf_nonzero": bf_nonzero,
        "gauge_row_audit": row_details,
        "corrections": corrections,
        "separator_checks": separator_checks,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (SOLUTION, LAYOUT, old_source, PREFLIGHT,
                         *(BASE / filename for filename in SEPARATORS),
                         Path(gate.__file__), Path(__file__))
        },
        "scope": "Corrects selected old-gauge RHS values and tests three published duals. It does not recompute every streamed gauge row, establish a solution of the full system, or decide irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), corrections, separator_checks)


if __name__ == "__main__":
    main()
