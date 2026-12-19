#!/usr/bin/env python3
"""Classify first-lift factor obstructions for degree-two scalar leaders."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PROJECTIONS = BASE / "coupled_vector_320_fk_n0_third_lift_affine_obstruction_v1.json"
FACTOR = BASE / "coupled_vector_320_fk_degree3_factor_block_v1.json"
KERNEL = BASE / "coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json"
OUT = BASE / "coupled_vector_320_fk_degree2_leading_first_lift_class_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_rank(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    rank = 0
    for column in range(len(a[0])):
        pivot = next((row for row in range(rank, len(a))
                      if a[row][column]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        value = a[rank][column]
        a[rank] = [x / value for x in a[rank]]
        for row in range(rank + 1, len(a)):
            if a[row][column]:
                value = a[row][column]
                a[row] = [x - value * y for x, y in zip(a[row], a[rank])]
        rank += 1
    return rank


def main():
    projections = json.loads(PROJECTIONS.read_text())
    factors = json.loads(FACTOR.read_text())["blocks"]
    kernel = json.loads(KERNEL.read_text())
    assert projections["passed"] and kernel["passed"]
    assert [x["weight_doubled"] for x in kernel["blocks"]] == [
        [2, 2, 0, 0], [2, 2, 2, 0], [2, 2, 2, 0]]
    cases = projections["cases"][1:]
    assert [c["name"] for c in cases] == [
        "kernel_36", "kernel_84_a", "kernel_84_b"]
    assert all(c["highest_coordinate_denominator"] == 1 for c in cases)
    a = []
    for block, factor in enumerate(factors):
        assert factor["exact_coefficient_rank"] == (10 if block == 0 else 7)
        for row in factor["coefficient_numerators"]:
            assert all(real == 0 for real, _ in row)
            entries = [imag for _, imag in row]
            a.append(entries + [0] * 8 if block == 0 else [0] * 11 + entries)
    assert len(a) == 24 and len(a[0]) == 19
    images = [c["highest_projection_coordinates"][0]
              + c["highest_projection_coordinates"][1] for c in cases]
    assert exact_rank(a) == 17
    augmented = [exact_rank([row + [image[i]]
                             for i, row in enumerate(a)])
                 for image in images]
    assert augmented == [18, 17, 17]
    joint = [row + [image[i] for image in images]
             for i, row in enumerate(a)]
    assert exact_rank(joint) == 18
    functional = [1831, 0, -77, 0, -231, 0, 0, 0, 223, 0, 0, 0, 0, 0]
    assert all(sum(functional[i] * a[i][j] for i in range(14)) == 0
               for j in range(19))
    pairings = [sum(functional[i] * image[i] for i in range(14))
                for image in images]
    assert pairings == [-10560, 0, 0]
    report = {
        "schema": "coupled-vector-320-fk-degree2-leading-first-lift-class-v1",
        "passed": True,
        "leading_kernel_dimension": 3,
        "degree3_active_factor_rank": 17,
        "individual_augmented_ranks": augmented,
        "joint_augmented_rank": 18,
        "spin9_128_left_annihilator": functional,
        "pairings_with_36_84a_84b": pairings,
        "first_lift_factor_surviving_subspace": "Exactly the span of the two 84 homogeneous scalar directions; any nonzero 36 component is obstructed.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PROJECTIONS, FACTOR, KERNEL, Path(__file__))},
        "boundary": "Exact highest-factor classification at the null special fibre. The two 84 lines pass the first-lift image test but full invariant degree-three correction vectors are not constructed here. No regular-DVR, physical-readout, or irreducibility result follows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "ranks": augmented,
                      "pairings": pairings}))


if __name__ == "__main__":
    main()
