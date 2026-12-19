#!/usr/bin/env python3
"""Independent Spin9-singlet dimension and two-coordinate scalar target audit."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRIMARY = BASE / 'theta4_scalar_target_basis.json'
OUT = BASE / 'theta4_scalar_target_independent_audit.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spinor_fourth_character() -> Counter:
    weights = list(itertools.product((1, -1), repeat=4)) * 2
    levels = [Counter({(0, 0, 0, 0): 1})] + [Counter() for _ in range(4)]
    for weight in weights:
        for degree in range(4, 0, -1):
            for old, multiplicity in levels[degree-1].items():
                key = tuple(old[i] + weight[i] for i in range(4))
                levels[degree][key] += multiplicity
    return levels[4]


def singlet_multiplicity(character: Counter) -> int:
    rho = (7, 5, 3, 1)
    total = 0
    for permutation in itertools.permutations(range(4)):
        parity = sum(permutation[i] > permutation[j]
                     for i in range(4) for j in range(i+1, 4)) & 1
        for signs in itertools.product((1, -1), repeat=4):
            determinant = (-1 if parity else 1) * signs[0] * signs[1] * signs[2] * signs[3]
            key = tuple(rho[i] - signs[i] * rho[permutation[i]] for i in range(4))
            total += determinant * character[key]
    return total


def lie_action(source: dict[int, complex], matrix) -> dict[int, complex]:
    result = defaultdict(complex)
    for mask, value in source.items():
        bits = [bit for bit in range(32) if mask & (1 << bit)]
        for beta in bits:
            old = mask ^ (1 << beta)
            remove_sign = -1 if (mask & ((1 << beta)-1)).bit_count() & 1 else 1
            for alpha in range(32):
                if old & (1 << alpha):
                    continue
                coefficient = matrix[alpha, beta]
                if not coefficient:
                    continue
                insert_sign = -1 if (old >> (alpha+1)).bit_count() & 1 else 1
                result[old | (1 << alpha)] += value * coefficient * remove_sign * insert_sign
    return {mask: value for mask, value in result.items() if value}


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    assert primary['passed']
    character = spinor_fourth_character()
    assert singlet_multiplicity(character) == 2
    columns = []
    bindings = [PRIMARY]
    for index in (29, 90):
        receipt = BASE / f'theta6_l_probe_column_{index}.json'
        payload = BASE / f'theta6_l_probe_column_{index}.sparse.json.gz'
        data = json.loads(receipt.read_text())
        assert data['payload_sha256'] == sha(payload)
        with gzip.open(payload, 'rt') as handle:
            records = json.load(handle)['rows']
        column = {mask: complex(re, im) for mask, re, im in records}
        assert len(column) == data['L330_theta4_support']
        columns.append(column)
        bindings += [receipt, payload]
    h = scalar.frame()[2]
    checks = 0
    for i, j in itertools.combinations(range(9), 2):
        matrix = h[i] @ h[j] / 2
        for column in columns:
            assert not lie_action(column, matrix)
            checks += 1
    masks = (417792, 245760)
    matrix = [[int(column.get(mask, 0).real) for column in columns] for mask in masks]
    assert matrix == [[-1408, 0], [-2816, 12096]]
    determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
    assert determinant == -17031168
    mutation = dict(columns[0])
    first_mask = min(mutation)
    mutation[first_mask] += 1
    mutation_residual = len(lie_action(mutation, h[0] @ h[8] / 2))
    assert mutation_residual > 0
    report = {
        'schema': 'direct-splitting-fourform330-theta4-scalar-target-independent-audit-v1',
        'passed': True,
        'primary_sha256': sha(PRIMARY),
        'spin9_singlet_multiplicity_lambda4_32': 2,
        'spin9_weyl_order': 384,
        'source_column_supports': [len(x) for x in columns],
        'all_cartesian_lie_checks': checks,
        'coordinate_masks': list(masks),
        'coordinate_matrix': matrix,
        'coordinate_determinant': determinant,
        'mutation_H0_H8_residual_support': mutation_residual,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'scope': 'Independent B4 Weyl-alternant singlet count on Λ4(16⊕16), all36 Cartesian Lie checks for two actual L330 images, and nonzero two-mask determinant. The two masks therefore separate every invariant theta-four scalar target. No C_sigma, Fhat or generic-null conclusion.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
