#!/usr/bin/env python3
"""Exact sampled radical-zero theta8 correction for the third defect."""

import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
IMAGE = BASE / 'coupled_third_old_theta8_k0k1_selected_image_sparse_v1.json.gz'
DEFECT = BASE / 'coupled_vector_320_theta2_third_selected_defect_sparse_v1.json.gz'
SCREEN = BASE / 'coupled_vector_320_theta2_third_j0_old_screen_v1.json'
OUT = BASE / 'coupled_vector_320_theta2_third_j0_old_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns, prime):
    basis = {}
    pivots = []
    for column in columns:
        vector = {(key, part): value % prime
                  for key, pair in column.items()
                  for part, value in enumerate(pair) if value % prime}
        while vector:
            pivot = min(vector)
            prior = basis.get(pivot)
            if prior is None:
                inv = pow(vector[pivot], -1, prime)
                basis[pivot] = {key: value*inv % prime
                                for key, value in vector.items()}
                pivots.append(pivot)
                break
            factor = vector[pivot]
            vector = {key: (vector.get(key, 0)-factor*prior.get(key, 0)) % prime
                      for key in set(vector)|set(prior)}
            vector = {key: value for key, value in vector.items() if value}
    return len(basis), pivots


def solve(matrix, rhs):
    n = len(matrix)
    a = [[Fraction(x) for x in row]+[Fraction(rhs[i])]
         for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if a[i][j])
        a[j], a[pivot] = a[pivot], a[j]
        f = a[j][j]
        a[j] = [x/f for x in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                f = a[i][j]
                a[i] = [x-f*y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def main():
    assert not OUT.exists()
    screen = json.loads(SCREEN.read_text())
    assert screen['passed'] and all(x['new_direction'] == 0
                                    for x in screen['two_prime_results'].values())
    with gzip.open(IMAGE, 'rt') as handle:
        data = json.load(handle)
    columns = [{(a, alpha, mask): (re, im)
                for a, alpha, mask, re, im in row['rows']
                if mask & 0xffff == 0}
               for row in data['columns']]
    with gzip.open(DEFECT, 'rt') as handle:
        records = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in records if mask & 0xffff == 0}
    chosen = []
    for j, column in enumerate(columns):
        if rank([columns[i] for i in chosen]+[column], 65521)[0] > len(chosen):
            chosen.append(j)
        if len(chosen) == 3:
            break
    assert len(chosen) == 3
    _, rows = rank([columns[j] for j in chosen], 65521)
    assert len(rows) == 3
    matrix = [[columns[j].get(key, (0, 0))[part] for j in chosen]
              for key, part in rows]
    rhs = [-defect.get(key, (0, 0))[part] for key, part in rows]
    coefficient = solve(matrix, rhs)
    residual = defaultdict(lambda: [Fraction(0), Fraction(0)])
    for key, value in defect.items():
        residual[key][0] += value[0]
        residual[key][1] += value[1]
    for j, value in zip(chosen, coefficient):
        for key, pair in columns[j].items():
            residual[key][0] += value*pair[0]
            residual[key][1] += value*pair[1]
    assert all(not x[0] and not x[1] for x in residual.values())
    terms = [[j, data['columns'][j]['k'], data['columns'][j]['branch'],
              data['columns'][j]['copy'], x.numerator, x.denominator]
             for j, x in zip(chosen, coefficient) if x]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-third-j0-old-exact-v1',
        'passed': True,
        'nonzero_old_theta8_terms': terms,
        'selected_radical_zero_target_keys_checked': len(residual),
        'all_selected_real_and_imaginary_residuals_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (IMAGE, DEFECT, SCREEN, Path(__file__))},
        'boundary': ('Exact cancellation of the fixed third defect on its '
                     'sampled radical-zero target support only. Radical '
                     'grades one and two, off-sample rows, vector theta8 '
                     'corrections and earlier correction freedom remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': terms, 'keys': len(residual)}))


if __name__ == '__main__':
    main()
