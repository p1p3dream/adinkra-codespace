#!/usr/bin/env python3
"""Selected old-gauge image rank of the nine W1408 old-overlap sources."""

import hashlib
import json
import random
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_nonold_source_screen_v1 import insert_exact
from direct_p04_w1408_raw_source_hom_span_v1 import source
from direct_p04_w1408_source_old_overlap_kernel_v1 import KERNEL
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
OLD_OVERLAP = BASE / "w1408_source_old_overlap_kernel_v1.json"
OUT = BASE / "w1408_old_overlap_gauge_selected_v1.json"
MAPS = [(name, copy) for name in KERNEL for copy in
        ((0, 1) if name.startswith("form") else (0,))]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def nullspace(rows, width):
    matrix = [[Fraction(value) for value in row] for row in rows]
    pivots = []
    rank = 0
    for column in range(width):
        target = next((i for i in range(rank, len(matrix))
                       if matrix[i][column]), None)
        if target is None:
            continue
        matrix[rank], matrix[target] = matrix[target], matrix[rank]
        divisor = matrix[rank][column]
        matrix[rank] = [value / divisor for value in matrix[rank]]
        for i in range(len(matrix)):
            if i != rank and matrix[i][column]:
                factor = matrix[i][column]
                matrix[i] = [a - factor * b for a, b in
                             zip(matrix[i], matrix[rank])]
        pivots.append(column)
        rank += 1
    free = [i for i in range(width) if i not in pivots]
    kernel = []
    for column in free:
        vector = [Fraction(0)] * width
        vector[column] = 1
        for row, pivot in enumerate(pivots):
            vector[pivot] = -matrix[row][column]
        assert all(sum(a * b for a, b in zip(original, vector)) == 0
                   for original in rows)
        kernel.append(vector)
    return pivots, kernel


def main():
    assert not OUT.exists()
    span = json.loads(SPAN.read_text())
    old_overlap = json.loads(OLD_OVERLAP.read_text())
    assert span["passed"] and old_overlap["passed"]
    columns = basis_columns(span)
    rng = random.Random(140821)
    triples = [(rng.randrange(32), rng.randrange(32), rng.randrange(32))
               for _ in range(300)]
    basis = {}
    selected = []
    coordinate_rows = 0
    for sample, (alpha, beta, epsilon) in enumerate(triples):
        maps = []
        for name, copy in MAPS:
            terms = [(index, value) for source_copy, index, value in
                     gate.sources(name, epsilon, beta)
                     if source_copy == copy]
            orders = [order for source_name, source_copy, order, mode in
                      columns if source_name == name and
                      source_copy == copy and mode == 0]
            image = defaultdict(Fraction)
            for coefficient, order in zip(KERNEL[name], orders):
                if coefficient:
                    for key, value in source(
                            name, terms, alpha, order).items():
                        image[key] += coefficient * value
            maps.append(image)
        for coordinate in sorted(set().union(*(set(w) for w in maps))):
            row = [w.get(coordinate, 0) for w in maps]
            coordinate_rows += 1
            pivot = insert_exact(basis, row)
            if pivot is not None:
                selected.append({
                    "sample": sample,
                    "gauge_input": [alpha, beta, epsilon],
                    "W1408_coordinate": list(coordinate),
                    "pivot": pivot,
                    "row": [str(value) for value in row],
                })
                print("rank", len(basis), "sample", sample,
                      "coordinate", coordinate, flush=True)
    assert len(basis) == len(selected) == 6
    pivots, kernel = nullspace(
        [[Fraction(value) for value in item["row"]]
         for item in selected], len(MAPS))
    assert len(kernel) == 3
    report = {
        "schema": "direct-p04-w1408-old-overlap-gauge-selected-v1",
        "passed": True,
        "old_overlap_source_maps": [[name, copy] for name, copy in MAPS],
        "sampled_old_gauge_charge_triples": len(triples),
        "nonzero_coordinate_rows_screened": coordinate_rows,
        "selected_exact_rank": len(basis),
        "selected_rows": selected,
        "selected_pivot_columns": pivots,
        "selected_kernel_basis": [[str(value) for value in row]
                                  for row in kernel],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, OLD_OVERLAP, Path(__file__))},
        "scope": "Three hundred deterministic old-gauge charge triples at p=e0, each evaluated on all nonzero W1408 coordinates of nine old-overlap source maps. Rank six is an exact selected lower bound; the three-dimensional kernel is only a sampled survivor until all 32,768 gauge triples are checked or a completeness theorem is supplied.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(basis), len(kernel), coordinate_rows)


if __name__ == "__main__":
    main()
