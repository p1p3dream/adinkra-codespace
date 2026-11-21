#!/usr/bin/env python3
"""Construct and test a full-tuple gauge-safe W320 reverse-cross source."""

import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

from direct_splitting_p04_w320_projected_gauge_rank_search import (
    BASE, ROOT, projected, raw_source, source_labels,
)

SCAN = BASE / "w320_projected_gauge_rank_search_32768_v1.json"
PREVIOUS = BASE / "w320_allaux_gauge_selected_exact_v1.json"
OUT = BASE / "w320_gauge_safe_reverse_witness_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def echelon(rows):
    basis = {}
    for original in rows:
        work = [Fraction(value) for value in original]
        for pivot in sorted(basis):
            if work[pivot]:
                factor = work[pivot]
                work = [x - factor * y for x, y in zip(work, basis[pivot])]
        pivot = next((i for i, value in enumerate(work) if value), None)
        if pivot is not None:
            factor = work[pivot]
            basis[pivot] = [x / factor for x in work]
    return basis


def main():
    assert not OUT.exists()
    scan = json.loads(SCAN.read_text())
    previous = json.loads(PREVIOUS.read_text())
    assert scan["passed"] and previous["passed"]
    assert scan["tuples_checked"] == 32768 and scan["projected_gauge_rank_mod_prime"] == 14
    assert not scan["reverse_in_exact_selected_rowspan"]
    labels = source_labels()
    assert previous["labels"] == [list(label) for label in labels]
    rows = [entry[3] for entry in scan["pivot_rows"]]
    basis = echelon(rows)
    assert len(rows) == len(basis) == 14
    reverse = [Fraction(value) for value in previous["reverse_row"]]
    remainder = reverse[:]
    for pivot in sorted(basis):
        if remainder[pivot]:
            factor = remainder[pivot]
            remainder = [x - factor * y for x, y in zip(remainder, basis[pivot])]
    free = next((i for i, value in enumerate(remainder) if value and i not in basis), None)
    assert free is not None
    kernel = [Fraction(0)] * len(labels)
    kernel[free] = 1
    for pivot in sorted(basis, reverse=True):
        kernel[pivot] = -sum(basis[pivot][j] * kernel[j]
                             for j in range(pivot + 1, len(labels)))
    assert all(sum(row[j] * kernel[j] for j in range(len(labels))) == 0 for row in rows)
    denominator = math.lcm(*(value.denominator for value in kernel))
    integers = [int(value * denominator) for value in kernel]
    divisor = math.gcd(*integers)
    integers = [value // divisor for value in integers]
    if sum(int(reverse[j]) * integers[j] for j in range(len(labels))) < 0:
        integers = [-value for value in integers]
    response = sum(int(reverse[j]) * integers[j] for j in range(len(labels)))
    assert response > 0
    support = [(i, value) for i, value in enumerate(integers) if value]
    assert support

    checked = nonzero_raw_cells = abs_raw_sum = maximum_raw = 0
    mutation = None
    for triple in itertools.product(range(32), repeat=3):
        raw = [0] * 352
        for index, coefficient in support:
            source = raw_source(labels[index], *triple)
            for i, value in enumerate(source):
                if value:
                    raw[i] += coefficient * value
        values = projected(raw)
        if any(values):
            raise AssertionError((triple, [(i, v) for i, v in enumerate(values) if v][:8]))
        checked += len(values)
        nonzero_raw_cells += sum(bool(value) for value in raw)
        abs_raw_sum += sum(abs(value) for value in raw)
        maximum_raw = max(maximum_raw, *(abs(value) for value in raw))
        if mutation is None:
            index = support[0][0]
            changed = projected(raw_source(labels[index], *triple))
            spot = next(((i, value) for i, value in enumerate(changed) if value), None)
            if spot is not None:
                mutation = [list(triple), index, spot[0], spot[1]]
    assert checked == 32768 * 352 and mutation is not None
    report = {
        "schema": "direct-splitting-p04-w320-gauge-safe-reverse-witness-v1",
        "passed": True,
        "source_labels": [list(label) for label in labels],
        "nonzero_source_coefficients": [[index, str(value)] for index, value in support],
        "reverse_row_response": str(response),
        "full_gauge_tuples_checked": 32768,
        "projected_gauge_cells_checked_zero": checked,
        "nonzero_unprojected_raw_cells": nonzero_raw_cells,
        "absolute_unprojected_raw_sum": str(abs_raw_sum),
        "maximum_abs_unprojected_raw_cell": str(maximum_raw),
        "one_coefficient_mutation_witness": mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SCAN, PREVIOUS, Path(__file__))},
        "scope": "One explicit integer combination in the 69-channel raw auxiliary-to-W320 source envelope has zero 11P320 image on every 32^3 fixed p=e0 archived old-gauge input tuple and nonzero selected reverse-cross response. This is source-level gauge compatibility only; other momentum orbits, auxiliary return and full supersymmetry closure remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), support, response)


if __name__ == "__main__":
    main()
