#!/usr/bin/env python3
"""Independent character and physical Lie audit of theta-eight scalar target."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta8_leading_scalar_target.json"
OUT = BASE / "theta8_leading_scalar_target_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exterior_three_character():
    weights = list(itertools.product((1, -1), repeat=4))
    levels = [Counter({(0, 0, 0, 0): 1})] + [Counter() for _ in range(3)]
    for weight in weights:
        for degree in range(3, 0, -1):
            for old, multiplicity in levels[degree - 1].items():
                key = tuple(old[i] + weight[i] for i in range(4))
                levels[degree][key] += multiplicity
    assert sum(levels[3].values()) == 560
    return levels[3]


def singlet_multiplicity(character):
    rho = (7, 5, 3, 1)
    total = 0
    for permutation in itertools.permutations(range(4)):
        parity = sum(permutation[i] > permutation[j]
                     for i in range(4) for j in range(i + 1, 4)) & 1
        for signs in itertools.product((1, -1), repeat=4):
            determinant = (-1 if parity else 1)
            for sign in signs:
                determinant *= sign
            key = tuple(rho[i] - signs[i] * rho[permutation[i]] for i in range(4))
            total += determinant * character[key]
    return total


def lie_action(source, matrix):
    result = defaultdict(complex)
    for mask, value in source.items():
        for beta in range(32):
            if not mask & (1 << beta):
                continue
            old = mask ^ (1 << beta)
            remove = -1 if (mask & ((1 << beta) - 1)).bit_count() & 1 else 1
            for alpha in range(32):
                if old & (1 << alpha):
                    continue
                coefficient = matrix[alpha, beta]
                if not coefficient:
                    continue
                insert = -1 if (old >> (alpha + 1)).bit_count() & 1 else 1
                result[old | (1 << alpha)] += value * coefficient * remove * insert
    return {mask: value for mask, value in result.items() if value}


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    three = exterior_three_character()
    pair = Counter()
    for a, am in three.items():
        for b, bm in three.items():
            pair[tuple(a[i] + b[i] for i in range(4))] += am * bm
    assert singlet_multiplicity(pair) == 2
    assert pair[(0, 0, 0, 0)] == 3824

    columns = [{mask: complex(re, im) for mask, re, im in records}
               for records in primary["physical_basis"]]
    assert [len(column) for column in columns] == [2576, 2560]
    assert all((mask & 65535).bit_count() == 3 for column in columns for mask in column)
    h = scalar.frame()[2]
    checks = 0
    for i, j in itertools.combinations(range(9), 2):
        matrix = h[i] @ h[j] / 2
        for column in columns:
            assert not lie_action(column, matrix), (i, j)
            checks += 1

    masks = (516096, 1468416)
    coordinate_matrix = [[int(column.get(mask, 0).real) for column in columns]
                         for mask in masks]
    assert coordinate_matrix == [[0, 4], [4, 0]]
    determinant = coordinate_matrix[0][0] * coordinate_matrix[1][1] - coordinate_matrix[0][1] * coordinate_matrix[1][0]
    assert determinant == -16
    mutated = dict(columns[0])
    first_mask = min(mutated)
    mutated[first_mask] += 1
    mutation_residual = len(lie_action(mutated, h[0] @ h[8] / 2))
    assert mutation_residual
    report = {
        "schema": "direct-splitting-fourform330-theta8-leading-scalar-target-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "spin9_singlet_multiplicity_lambda3_16_tensor_lambda3_16": 2,
        "abstract_zero_weight_columns": pair[(0, 0, 0, 0)],
        "physical_basis_supports": [len(column) for column in columns],
        "all_cartesian_lie_checks": checks,
        "coordinate_masks": list(masks),
        "coordinate_matrix": coordinate_matrix,
        "coordinate_determinant": determinant,
        "mutation_H0_H8_residual_support": mutation_residual,
        "scope": "Independent B4 Weyl-alternant singlet count on Λ3(16)⊗Λ3(16), all36 Cartesian Lie checks for the two archived physical target tensors, and exact two-mask separation. No θ8 source-kernel or momentum-lift claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
