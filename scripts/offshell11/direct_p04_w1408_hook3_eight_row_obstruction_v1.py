#!/usr/bin/env python3
"""Exact eight-row no-go for the single W1408 hook3 repair column."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w1408_hook3_separator_escape_v1 import source
from direct_p04_w1408_hook3_selected35_rank_v1 import rank_mod
from direct_p04_w320_mixed_joint_raw87_separator_v1 import DEN, reverse_row
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, source_labels,
)
from p04_new_fermion1408_threeform_curvature import return_form3
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SEPARATOR = BASE / "w320_mixed_joint_raw87_separator_v1.json"
ESCAPE = BASE / "w1408_hook3_separator_escape_v1.json"
RANK35 = BASE / "w1408_hook3_selected35_rank_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w1408_hook3_eight_row_obstruction_v1.json"
WEIGHTS = [
    ("holdout:form1:0:0:31", Fraction(1)),
    ("seed:18", Fraction(1)),
    ("seed:7", Fraction(-2)),
    ("seed:11", Fraction(1, 2)),
    ("seed:8", Fraction(-1, 2)),
    ("reverse:hook1:0:1:14", Fraction(-11)),
    ("reverse:form2:0:0:14", Fraction(-1)),
    ("seed:6", Fraction(-6)),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    preflight = json.loads(PREFLIGHT.read_text())
    separator = json.loads(SEPARATOR.read_text())
    escape = json.loads(ESCAPE.read_text())
    rank35 = json.loads(RANK35.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert all(item["passed"] for item in (
        preflight, separator, escape, rank35, solution))
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    archived = ROOT / layout["path"]
    assert sha(archived) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"]
                  if item["name"] == "BF")
    with archived.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from(
            "<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + index))[0]
            for index in range(352)]
    bf_nonzero = [(index, value) for index, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    functional = []
    for index in range(352):
        unit = [0] * 352
        unit[index] = 1
        image = projected(unit)
        value = sum(coefficient * image[target]
                    for target, coefficient in bf_nonzero)
        if value:
            functional.append((index, value))
    coefficients = {
        item["irrep"]: [[int(Fraction(value) * DEN) for value in row]
                        for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    holdout = reverse_row("form1", 0, 0, 31, source_labels(),
                          coefficients, bf_nonzero, functional)
    assert holdout[87] == 0
    selected = {}
    for key, _ in WEIGHTS:
        if key.startswith("holdout:"):
            selected[key] = holdout[:87] + [0, holdout[87]]
        elif key.startswith("seed:"):
            seed = preflight["pivot_rows"][int(key.split(":")[1])]
            value = Fraction(0)
            if seed["kind"] == "gauge":
                for copy, index, coefficient in gate.sources(
                        "hook3", seed["old_gauge_spinor"],
                        seed["old_auxiliary_charge"]):
                    assert copy == 0
                    value -= coefficient * return_form3(
                        source(index, seed["source_charge"]), 0).get((3, 4, 5), 0)
            old = seed["row"]
            selected[key] = old[:87] + [value, old[87]]
        else:
            old = separator["separator_input_rows"][key]
            selected[key] = old[:87] + [0, old[87]]
    assert len(selected) == 8
    combination = [sum(weight * selected[key][column]
                       for key, weight in WEIGHTS) for column in range(89)]
    assert combination[:88] == [0] * 88
    assert combination[88] == 1372140
    rows = [selected[key] for key, _ in WEIGHTS]
    ranks = {}
    for prime in (1000000007, 1000000009, 65521):
        source_rank = rank_mod(rows, 88, prime)
        augmented_rank = rank_mod(rows, 89, prime)
        assert (source_rank, augmented_rank) == (7, 8)
        ranks[str(prime)] = [source_rank, augmented_rank]
    report = {
        "schema": "direct-p04-w1408-hook3-eight-row-obstruction-v1",
        "passed": True,
        "momentum": "e0",
        "spatial_old_A3_target": [3, 4, 5],
        "W320_raw_columns": 87,
        "added_W1408_hook3_columns": 1,
        "selected_rows": 8,
        "exact_source_column_combination_zero": True,
        "exact_rhs_combination": str(combination[88]),
        "three_prime_source_and_augmented_ranks": ranks,
        "separator": [[key, str(weight)] for key, weight in WEIGHTS],
        "separator_input_rows": {key: [str(value) for value in selected[key]]
                                 for key, _ in WEIGHTS},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PREFLIGHT, SEPARATOR, ESCAPE, RANK35,
                                      SOLUTION, LAYOUT, archived,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "A new form1-copy0 reverse row gives an exact eight-row contradiction for all 87 W320 outer columns plus this one covariant W1408 hook3 source-return column. It does not exclude the other 31 W1408 first-jet Hom channels, changed arrows/gauge, higher degrees, other parents or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), combination[88], ranks)


if __name__ == "__main__":
    main()
