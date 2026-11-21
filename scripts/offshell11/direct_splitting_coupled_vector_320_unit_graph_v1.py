#!/usr/bin/env python3
"""Exact rational vector-to-fourform correction graph in the 120 block."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REDUCED = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_reduced_14_v1.json"
ESSENTIAL = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_vector_essential_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_graph_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(x):
    return [x.numerator, x.denominator]


def main():
    assert not OUT.exists()
    data = json.loads(REDUCED.read_text())
    essential = json.loads(ESSENTIAL.read_text())
    assert data["passed"] and essential["passed"]
    vector_columns = essential["vector_column_indices"]
    form_columns = essential["strict_fourform_column_indices"]
    kernel = data["kernel_basis"]
    # V has rows indexed by vector slots and columns by kernel vectors.
    v = [[Fraction(kernel[c][j]) for c in range(2)]
         for j in vector_columns]
    det = v[0][0] * v[1][1] - v[0][1] * v[1][0]
    assert det == essential["kernel_to_vector_projection_determinant"]
    inverse = [[v[1][1] / det, -v[0][1] / det],
               [-v[1][0] / det, v[0][0] / det]]
    graph = []
    for j in form_columns:
        row = [Fraction(kernel[c][j]) for c in range(2)]
        graph.append([sum(row[k] * inverse[k][a] for k in range(2))
                      for a in range(2)])
    matrix = data["projected_matrix"]
    for row in matrix:
        assert all(sum(Fraction(row[j]) * graph[k][a]
                       for k, j in enumerate(form_columns)) +
                   row[vector_columns[a]] == 0
                   for a in range(2))
    image = data["filtered_image_row"]
    image_on_vector = [sum(Fraction(image[j]) * graph[k][a]
                           for k, j in enumerate(form_columns))
                       for a in range(2)]
    assert all(image[j] == 0 for j in vector_columns)
    assert all(image_on_vector)
    result = {
        "schema": "coupled-vector-320-unit-graph-v1",
        "passed": True,
        "momentum": "p=e0",
        "form_column_indices": form_columns,
        "vector_column_indices": vector_columns,
        "rational_form_correction_for_unit_vector_inputs": [
            [encode(value) for value in row] for row in graph
        ],
        "image_on_unit_vector_inputs": [encode(value)
                                        for value in image_on_vector],
        "all_14_coupled_rows_replayed_zero": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (REDUCED, ESSENTIAL, Path(__file__))},
        "boundary": "Exact rational graph at unit nonnull momentum only. The displayed fractions are basis normalization artifacts, not split-null Smith valuations or a polynomial source section.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "graph_nonzero_rows": sum(any(row) for row in graph),
                      "image": result["image_on_unit_vector_inputs"]}))


if __name__ == "__main__":
    main()
