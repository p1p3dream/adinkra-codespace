#!/usr/bin/env python3
"""Eight-row obstruction after admitting hook3 and form3-copy1 W1408 columns."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w1408_hook3_selected35_rank_v1 import rank_mod
from direct_p04_w320_mixed_joint_raw87_separator_v1 import DEN, reverse_row
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, source_labels,
)
from p04_new_fermion1408_hook429_probe_v2 import projector
from p04_new_fermion1408_threeform_curvature import raw_curvature, return_form3
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
FIRST = BASE / "w1408_hook3_eight_row_obstruction_v1.json"
FORM3 = BASE / "w1408_form3copy1_eight_dual_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w1408_two_channel_eight_row_obstruction_v1.json"
WEIGHTS = [
    ("holdout:form3:1:53:24", Fraction(1)),
    ("seed:7", Fraction(-1, 3)),
    ("holdout:form1:0:0:31", Fraction(-1, 3)),
    ("seed:18", Fraction(-1, 3)),
    ("seed:11", Fraction(-1, 6)),
    ("seed:8", Fraction(1, 6)),
    ("reverse:hook1:0:1:14", Fraction(11, 3)),
    ("reverse:form2:0:0:14", Fraction(1, 3)),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def form3_value(index, source_charge, return_charge):
    exterior = gate.INDEX["form3"][index]
    image = projector(raw_curvature({exterior: 1}, 0, source_charge))
    return -return_form3(image, return_charge).get((3, 4, 5), 0)


def main():
    assert not OUT.exists()
    first = json.loads(FIRST.read_text())
    form3 = json.loads(FORM3.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert all(item["passed"] for item in (first, form3, preflight, solution))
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
    holdout = reverse_row("form3", 1, 53, 24, source_labels(),
                          coefficients, bf_nonzero, functional)
    assert holdout[-1] == 0
    selected = {}
    for key, _ in WEIGHTS:
        if key == "holdout:form3:1:53:24":
            selected[key] = holdout[:87] + [0, form3_value(53, 24, 0), holdout[87]]
        else:
            prior = [Fraction(value) for value in first["separator_input_rows"][key]]
            value = Fraction(0)
            if key.startswith("seed:"):
                seed = preflight["pivot_rows"][int(key.split(":")[1])]
                if seed["kind"] == "reverse":
                    if seed["copy"] == 1:
                        index = gate.INDEX["form3"].index(tuple(seed["auxiliary_input_triple"]))
                        value = form3_value(index, seed["source_charge"],
                                            seed["return_charge"])
                else:
                    value = sum(coefficient * form3_value(
                        index, seed["source_charge"], 0)
                        for copy, index, coefficient in gate.sources(
                            "form3", seed["old_gauge_spinor"],
                            seed["old_auxiliary_charge"])
                        if copy == 1)
            selected[key] = prior[:88] + [value, prior[88]]
    rows = [selected[key] for key, _ in WEIGHTS]
    combined = [sum(weight * selected[key][column]
                    for key, weight in WEIGHTS) for column in range(90)]
    assert combined[:89] == [0] * 89
    assert combined[89] == -457380
    # The prior rank helper handles one new rational column. Clear both
    # denominators here before checking the two-column matrix at three primes.
    ranks = {}
    for prime in (1000000007, 1000000009, 65521):
        def rank(width):
            basis = {}
            for original in rows:
                denominator = original[87].denominator * original[88].denominator
                work = {index: int(value * denominator) % prime
                        for index, value in enumerate(original[:width])
                        if int(value * denominator) % prime}
                while work:
                    pivot = min(work)
                    if pivot not in basis:
                        inverse = pow(work[pivot], -1, prime)
                        basis[pivot] = {index: value * inverse % prime
                                        for index, value in work.items()}
                        break
                    factor = work.pop(pivot)
                    for index, value in basis[pivot].items():
                        if index == pivot:
                            continue
                        updated = (work.get(index, 0) - factor * value) % prime
                        if updated:
                            work[index] = updated
                        else:
                            work.pop(index, None)
            return len(basis)
        ranks[str(prime)] = [rank(89), rank(90)]
        assert ranks[str(prime)] == [7, 8]
    report = {
        "schema": "direct-p04-w1408-two-channel-eight-row-obstruction-v1",
        "passed": True,
        "W320_raw_columns": 87,
        "W1408_columns": ["hook3 first-jet source with constant return",
                           "form3-copy1 curvature source with constant return"],
        "selected_rows": 8,
        "exact_source_column_combination_zero": True,
        "exact_rhs_combination": str(combined[89]),
        "three_prime_source_and_augmented_ranks": ranks,
        "separator": [[key, str(weight)] for key, weight in WEIGHTS],
        "separator_input_rows": {key: [str(value) for value in selected[key]]
                                 for key, _ in WEIGHTS},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (FIRST, FORM3, PREFLIGHT, SOLUTION,
                                      LAYOUT, archived, Path(gate.__file__),
                                      Path(__file__))},
        "scope": "A new form3-copy1 reverse holdout excludes the W320 outer envelope plus these two audited W1408 source-return columns. It does not by itself exclude the other W1408 first-jet channels, changed arrows/gauge, higher degrees or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), combined[89], ranks)


if __name__ == "__main__":
    main()
