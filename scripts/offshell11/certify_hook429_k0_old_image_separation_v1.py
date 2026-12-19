#!/usr/bin/env python3
"""Certify that the degree-zero hook image adds an old-image direction."""

import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
MATRIX = OLD / 'coupled_vector_320_normalized_scalar_full_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
HOOK = BASE / 'hook429_k0_physical_operator_v1.json'
OUT = BASE / 'hook429_k0_old_image_separation_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_and_minor(matrix, prime):
    work = matrix.copy()
    row_ids = list(range(work.shape[0]))
    pivot_columns = []
    rank = 0
    determinant = 1
    swaps = 0
    for column in range(work.shape[1]):
        candidates = np.flatnonzero(work[rank:, column])
        if not len(candidates):
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
            row_ids[rank], row_ids[pivot] = row_ids[pivot], row_ids[rank]
            swaps += 1
        value = int(work[rank, column])
        determinant = determinant * value % prime
        inverse = pow(value, -1, prime)
        work[rank, column:] = work[rank, column:] * inverse % prime
        below = np.flatnonzero(work[rank + 1:, column]) + rank + 1
        if len(below):
            factors = work[below, column].copy()
            work[below, column:] = (
                work[below, column:] - factors[:, None] * work[rank, column:]
            ) % prime
        pivot_columns.append(column)
        rank += 1
    if swaps % 2:
        determinant = -determinant % prime
    return {'rank': rank, 'pivot_columns': pivot_columns,
            'selected_original_rows': row_ids[:rank],
            'selected_minor_determinant_mod_prime': determinant
            if rank == matrix.shape[1] else None}


def main():
    old = json.loads(MATRIX.read_text())
    index = json.loads(INDEX.read_text())
    hook = json.loads(HOOK.read_text())
    assert old['passed'] and index['passed'] and hook['passed']
    assert old['shape'] == [496, 393]
    assert index['target_line_ids'][0]['row'] == 0
    assert index['target_line_ids'][0]['factor_highest_copy'] == 0
    assert index['target_line_ids'][0]['radical_degree'] == 0
    assert hook['attempts'][0]['coefficient_matrix'] == [
        [[0, 185856], [0, 0]], [[0, 0], [0, 0]]]
    assert hook['attempts'][1]['coefficient_matrix'] == [
        [[0, 0], [0, 185856]], [[0, 0], [0, 0]]]
    checks = []
    for prime in (65537, 998244353):
        phase = pow(3, (prime - 1) // 4, prime)
        assert phase * phase % prime == prime - 1
        assert 185856 % prime
        for s in (0, 1):
            matrix = np.zeros((496, 394), dtype=np.int64)
            for row, column, degree, rn, rd, inn, ind in old['entries']:
                real = rn * pow(rd, -1, prime)
                imag = inn * pow(ind, -1, prime)
                value = (real + phase * imag) % prime
                matrix[row, column] = (
                    matrix[row, column] + value * pow(s, degree, prime)
                ) % prime
            matrix[0, 393] = 1
            old_check = rank_and_minor(matrix[:, :393], prime)
            joined = rank_and_minor(matrix, prime)
            assert old_check['rank'] == (387 if s == 0 else 393)
            assert joined['rank'] == old_check['rank'] + 1
            assert joined['pivot_columns'][-1] == 393
            checks.append({'prime': prime, 'phase': phase, 's_value': s,
                           'old_rank': old_check['rank'],
                           'old_plus_hook_line_rank': joined['rank'],
                           'selected_original_rows': joined['selected_original_rows'],
                           'joined_minor_determinant_mod_prime':
                           joined['selected_minor_determinant_mod_prime']})
    report = {
        'schema': 'hook429_k0_old_image_separation_v1',
        'passed': True,
        'scope': 'One fixed degree-zero hook429 image is outside the old 393-column scalar image at s=0 and generically. This is not an overlap, mixed kernel, physical readout, or completed parent.',
        'target_row': 0,
        'hook_coefficient': [0, 185856],
        'checks': checks,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (MATRIX, INDEX, HOOK)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank_pairs': [(x['old_rank'], x['old_plus_hook_line_rank'])
                                     for x in checks]}))


if __name__ == '__main__':
    main()
