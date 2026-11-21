#!/usr/bin/env python3
"""Exact degree-four factor preimage for the surviving 84 leader combination."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
AFFINE = BASE / "coupled_vector_320_fk_degree2_84_second_lift_affine_class_v1.json"
FACTOR = BASE / "coupled_vector_320_fk_degree4_factor_block_v1.json"
OUT = BASE / "coupled_vector_320_fk_degree2_84_survivor_grade4_preimage_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix):
    work = [[Fraction(x) for x in row] for row in matrix]
    value = 0
    for column in range(len(work[0])):
        pivot = next((row for row in range(value, len(work))
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[value], work[pivot] = work[pivot], work[value]
        entry = work[value][column]
        work[value] = [x / entry for x in work[value]]
        for row in range(value + 1, len(work)):
            if work[row][column]:
                entry = work[row][column]
                work[row] = [x - entry * y for x, y in zip(work[row],
                                                            work[value])]
        value += 1
    return value


def main():
    affine = json.loads(AFFINE.read_text())
    factors = json.loads(FACTOR.read_text())["blocks"]
    assert affine["passed"] and len(factors) == 5
    numerator = [[0, 0, 77, 0, 0, 0],
                 [-154, 0, 0, 0, 0],
                 [0, 0, 0, 0, 0],
                 [0, 154, 0, 0, 0, 0, 0],
                 [154, 0]]
    channels = []
    for block, factor in enumerate(factors):
        y = [4 * a - 21 * b for a, b in zip(
            affine["cases"][0]["highest_projection_coordinates"][block],
            affine["cases"][1]["highest_projection_coordinates"][block])]
        assert factor["coefficient_denominator"] == 1
        matrix = [[imag for real, imag in row]
                  for row in factor["coefficient_numerators"]]
        assert all(real == 0 for row in factor["coefficient_numerators"]
                   for real, _ in row)
        assert all(sum(x * z for x, z in zip(row, numerator[block])) ==
                   -64 * target for row, target in zip(matrix, y))
        assert rank(matrix) == factor["exact_coefficient_rank"]
        assert rank([row + [target] for row, target in zip(matrix, y)]) == rank(matrix)
        channels.append({
            "weight_doubled": factor["weight_doubled"],
            "source_highest_numerator": numerator[block],
            "source_highest_denominator": 64,
            "target_highest_residual": y,
            "exact_image_relation": "A_imag * source_highest_numerator = -64 * target_highest_residual",
        })
    report = {
        "schema": "coupled-vector-320-fk-degree2-84-survivor-grade4-preimage-v1",
        "passed": True,
        "leading_combination": [4, -21],
        "degree3_homogeneous_shifts_used": [0, 0],
        "channels": channels,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (AFFINE, FACTOR, Path(__file__))},
        "boundary": "Exact degree-four active-factor preimage of the one surviving degree-two 84 leading combination. No homogeneous degree-three shift is needed in this normalization. Full invariant degree-four source vectors, regular-DVR lift, physical readout, and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT)}))


if __name__ == "__main__":
    main()
